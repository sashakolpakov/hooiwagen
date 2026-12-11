# Complete translated lists in products of binary Euclidean lattices

Let \(P=B_1\otimes_{\mathbb Z}\cdots\otimes_{\mathbb Z} B_h\) be given in tensor coordinates with the Euclidean tensor metric. Each \(B_i\) is a rank-two lattice with any positive definite rational Gram, and \(N=2^h\). Use \(\mu(L)\) for the least nonzero **squared** norm. Given a rational target \(z\) in the ambient real space and a rational \(C\ge1\), there is a deterministic classical algorithm listing exactly
\[
                \{w\in P:\ \|w-z\|^2\le C\,\mu(P)\}.
\]
Write \(\nu=\log 2/\log(3/2)\). In the explicit dimension \(N\) its bit cost is
\[
             (2N)^{O((C+1)^\nu)}\,\operatorname{poly}(\beta)
\]
with fixed exponent on the input bit length \(\beta\). In particular every fixed ratio has polynomial cost, and \(C=O((\log(2N))^{\log_2(3/2)})\) gives strict quasipolynomial cost. The list and cost include ties and tensors that are not products of vectors. An arbitrary supplied rational section or integral sublattice is handled by exact membership filtering, with its original coordinates recovered by integer normal forms. For a shortest-word search in the induced tensor metric, the cheapest surviving nonzero point in the centered list is exact whenever there is one. One may try increasing ratios without knowing the section minimum. More generally each candidate may be checked and scored in a supplied original metric under a proved transfer of a minimum. Tensor-product minima were studied in Kitaoka's E-type theory; the algorithm below gives the complete wider ball and all translations in the binary-factor case. [Background on Euclidean lattice tensor products](https://theoryofcomputing.org/articles/v008a023/v008a023.pdf#page=6)

## Two contractions with a shared energy bound

Gauss-reduce a basis \(u,v\) of the first factor. Reverse a sign if necessary, so that \(a=\|u\|^2=\mu(B_1)\), \(\|v\|^2=as\), \(\langle u,v\rangle=-at\), where \(s\ge1\) and \(0\le t\le1/2\). Use \(M\) for the product of the remaining factors, or \(\mathbb Z\) if none remain. Write the displacement from a target in these coordinates as \(u\otimes X+v\otimes Y\). For a zero target \(X,Y\) are lattice vectors of \(M\). For an affine target they are errors relative to its two slices. In either case its squared norm divided by \(a\) is exactly
\[
      (1-t)\|X\|^2+(s-t)\|Y\|^2+t\|X-Y\|^2.
\]
Let \(p\le q\le r\) be the three squared norms \(\|X\|^2,\|Y\|^2,\|X-Y\|^2\), sorted and divided by \(\mu(M)\). Decreasing \(s\) to 1 can only lower this expression. With the resulting weights \(1-t,1-t,t\), their total less their largest equals 1. Assigning the largest weight to the least norm gives
\[
       \|u\otimes X+v\otimes Y\|^2/(a\mu(M))
                       \ \ge\ q+(1-t)p\ \ge\ q+p/2 .
\]
Any two of \(X,Y,X-Y\), with their names retained, recover both slices by addition or subtraction.

For the zero target a nonzero rational-rank-one tensor has the form \(w=b\otimes m\) for \(b\in B_1,\ m\in M\) both nonzero: take a primitive generator on the rational line containing \(X,Y\) in \(M\). If \(X,Y\) are independent, so are any two named contractions and all three are nonzero. Then \(p,q\ge1\), and the displayed cost is at least \(3/2\). It follows by induction that \(\mu(P)=\prod_i\mu(B_i)\), and all minima are products. Gauss reduction and rational arithmetic compute this scale from the written factors.

## Forming the entire ball at the origin

Use the grid step \(\Delta=1/16\) and the offset \(a_0=3\Delta\). Store distinct nonzero vectors for every suffix product and every grid ratio \(c\) from 1 through \(C_0=\lceil C/\Delta\rceil\Delta\). At a leaf, enumerate all binary vectors through the specified radius in a Gauss-reduced basis. The two reduced coefficients are \(O(\sqrt c)\) in magnitude: the second squared Gram–Schmidt length is at least \(3\mu(B_i)/4\), and the projection of \(v\) on \(u\) has coefficient of absolute value at most \(1/2\). Thus both the leaf time and cardinality are polynomial in \(c+1\) and in the bit length for arithmetic.

At an internal step take the following union and check the true rational squared cap on each generated candidate.

* For a pure tensor use all binary vectors \(b\ne0\) through \(c\mu(B_i)\) and the nonzero child list at \(c\). This includes all pure possibilities, also when one named slice is zero.
* For rank two, try each ordered pair of distinct contraction names and all grid caps \(1\le p'\le q'\le c\) satisfying \(q'+p'/2\le c+3\Delta/2\). Try the Cartesian product of the two suffix lists at \(p',q'\) and reconstruct the original tensor from its named contractions. If the true ordered least two normalized energies are \(p,q\), rounding each upwards to the grid gives just such a pair, since \(c\) itself is a grid value and \(q\le c\).

Here the cost of a large list at one child cannot be charged again at the same cap for an independent second child. For any tried pair set \(u'=p'-a_0,\ v'=q'-a_0\). They are positive and \(c-a_0\ge v'+u'/2\). For \(0\le u'\le v'\),
\[
              (v'+u'/2)^\nu\ge(v')^\nu+(u')^\nu.
\]
Indeed the convex function \((1+x^\nu)^{1/\nu}\) lies below its chord over \(0\le x\le1\), whose slope is \(2^{1/\nu}-1=1/2\). Thus the product of child list sizes bounded by \(2^{A(j-1)(p'-a_0)^\nu}\) and \(2^{A(j-1)(q'-a_0)^\nu}\) is at most \(2^{A(j-1)(c-a_0)^\nu}\), where \(j\) is the number of factors left. There are \(O((c+1)^2)\) grid pairs, a constant number of names, and polynomially many binary pure factors. Their sum is absorbed by \(2^{A(c-a_0)^\nu}\) for a universal \(A\). Induction bounds the number of candidates generated before deduplication at every node and cap by \(2^{A j(c-a_0)^\nu}\). Suffix and cap tables are constructed once. Check and deduplicate by exact integer coordinates, and filter the last rounded cap at the exact input \(C\).

The bit work per candidate is polynomial, with exponent independent of the depth. In reduced coordinates an integer reconstructed by adding or subtracting two child entries at most doubles their maximum, and in a pure step each coefficient is multiplied by a binary factor coefficient of magnitude \(O(\sqrt{C_0}+1)\). Over \(h\) steps this adds \(O(h\log(C_0+2))\) bits. Products of the rational Gram entries and of the binary integer changes of basis have bit lengths polynomial in the full written input and \(N\); they need not be recomputed recursively from unreduced fractions. Grade tests may use the single expanded rational tensor Gram. The \(O(h(C_0+1))\) tables and polynomial work per candidate give the asserted cost.

## Arbitrary targets without a nearby word

Any nonempty list at target \(z'\) and ratio \(c\) injects by translation by one of its words into the centered list at \(4c\), with zero included. This is a cardinality bound and does not call for a supplied word. To form the affine lists, write \(z'=u\otimes z_1+v\otimes z_2\) and recursively compute the lists at the three targets \(z_1,z_2,z_1-z_2\) in the suffix, all at the original ratio \(C\). For a sought word with lattice slices \(x,y\), two of the errors at these targets have squared norm at most \(C\mu(M)\) by the shared energy bound. Therefore the union over pairs of names and complete returned lists reconstructs all possible \(x,y\); filter in the actual metric. This includes dependent errors and exact zero errors. At a leaf enumerate the two integer coefficients in intervals of width \(O(\sqrt C+1)\) around the appropriate shifted Gram–Schmidt centers; this bound is independent of target size. There are at most \(1+3+\cdots+3^h\) target nodes, conditional on no unknown lattice choices. Every child list has size at most \(1+(2N)^{O((4C+1)^\nu)}\) by the centered proof. Squaring this bound for the attempted joins still gives the stated cost. Intermediate target coefficients are signed sums of original reduced-coordinate entries with at most \(2^h\) terms; a common original denominator keeps the bit bound polynomial. Actual returned coordinates are polynomial-bit as well since their reduced-coordinate difference from a target is bounded by the cap and the rational inverse Gram. Checking the final section equations does not assume any favorable density in this list.

With the original weights the two smallest sum to 1. The same rearrangement gives \(q+\alpha_i p\) with \(\alpha_i=\min(1,s_i-t_i)\). For \(\alpha=\min_i\alpha_i\), use the grid gate \(q'+\alpha p'\le c+(1+\alpha)\Delta\) and exponent \(\log 2/\log(1+\alpha)\). The same grid offset works since \((1+\alpha)\Delta\le\alpha a_0\). In particular \(\alpha=1\) allows \(C=O(\log N)\) at the same strict budget.

The ambient cap ratio and the ability to write the tensor metric and filter genuine original points are essential hypotheses of the section application. Highly accurate representations of arbitrary metrics by primitive sections alone supply no upper bound on this ratio.
