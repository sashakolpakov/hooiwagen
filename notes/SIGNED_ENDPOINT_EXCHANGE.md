# Recovering a short word from a tied signed endpoint

Let \(P=\ker(e:\mathbb Z^n\to\mathbb F_p)\), where \(e(x)=\sum_i\omega^i x_i\), and use \(q(x)=\sum_i x_i^2\). Write \(B\ge1\) for an integer cap. Fix an integral score \(w\cdot x=s\ne0\), with \(\|w\|_\infty\le W\), and an integer row \(h\) reducing to a nonzero scalar times \(e\) modulo \(p\). Allow a center \(pj\). The signed key of \(x\) is \(h\cdot x-pj\); \(x\) is foreign when \(e(x)\ne0\).

**Endpoint theorem.** Let \(M\) be a polynomial of degree \(k\) in the physical integer coordinates reduced in a field. Suppose two distinct foreign words maximize the signed key subject to \(q(x)\le B,\ w\cdot x=s,\ M(x)\ne0\). If \(B\) exceeds an absolute constant times \((2k+1)^8(W+1)^4\), one can construct from these endpoints a nonzero \(z\in P\) with \(q(z)\le B\). This takes a polynomial number of operations in the input lengths and numerical \(B,W\), times \(2^{O(k)}\). Below the threshold, complete search through the cap costs at most \((2n+1)^B\) times polynomial verification cost and decides the original problem with a witness on YES. Evaluations of the supplied mark are charged. For polylogarithmic \(k,W\) and polynomial \(B\) the total bound is quasipolynomial.

At \(B=\mu(P)=\min_{0\ne x\in P}q(x)\), every output is a minimum of the original lattice. A new word can have score zero. The score and mark guide the search for an original minimum. Only the improvement branch below preserves both for the returned word. For the exact implementation of the endpoint query with prime-field marks see the final section.

**First-shell consequence.** When \(M\) is over \(\mathbb F_p\) and \(B=\mu(P)\) is sufficiently large compared with its degree and the score weights, a tied foreign maximum is itself impossible. Thus this mechanism cannot force coverage of the large native first shell. Directly exposed native words and equations combining different charts remain possible. The proof follows the balancing argument below.

## Swapping unit slots

Take distinct maximizing words \(x,y\) and put \(\delta=y-x\). Their common key gives \(h\cdot\delta=0\). Return \(\delta\) immediately if \(q(\delta)\le B\). Otherwise \(B<q(\delta)\le4B\).

Represent a coordinate of magnitude \(a\) by distinct slots of its sign at levels \(1,\ldots,a\), each contributing one signed physical unit. The level costs are \(1,3,\ldots,2a-1\), with sum \(a^2\). Each word also has an initial segment of distinct dummy slots of cost one and physical value zero, for a total cost of exactly \(B\). From the symmetric difference of the two representations, make a list of operations that remove a slot of \(x\) or add a slot of \(y\). Physical contributions are sign-conformal to \(\delta\) in every coordinate. This follows from nested initial segments for equal digit signs and from opposite signed units moving in the same direction for opposite digit signs.

Every operation has an integral change of cost bounded by \(C=\max(1,2\lfloor\sqrt B\rfloor-1)\) in magnitude and an integral change of score bounded by \(W'=\max(1,W)\). Both changes sum to zero over the entire list. Partition it into inclusion-minimal nonempty blocks on which both changes sum to zero. Each block has length at most

\[
                 K_0=(4C+1)(4W'+1).
\]

Indeed, scale the two coordinates by \(1/C,1/W'\). The planar Steinitz lemma orders a zero-sum block with every partial sum in the ball of radius two for the maximum norm. Until the final return, all integral partial sums must be distinct by minimality. Counting them gives the bound. The blocks can be found without computing a Steinitz ordering. A 0–1 dynamic program finds a nonempty zero subset of minimum cardinality, which is removed before repeating. The ranges for its two partial sums are \(O(B)\) and \(O(BW')\), respectively, since the two records each cost \(B\) and have at most \(B\) slots. [Eisenbrand and Weismantel, Theorem 1](https://arxiv.org/pdf/1707.00481)

Exchange any union of whole blocks between the two records. Cost and score are preserved on both sides. Distinct slots of a given sign and coordinate at arbitrary levels cost at least the square of their number. If the new record contains \(a\) positive and \(b\) negative slots at a coordinate, its cost there is at least \(a^2+b^2\ge(a-b)^2\). Thus both resulting physical words lie in the original **ball**. An individual exchange need not preserve an exact shell.

Use the following mark test twice. For \(t=2k+1\) prospective moves with physical vectors \(b_1,\ldots,b_t\), consider the polynomial

\[
 M\Big(x+\sum_i z_i b_i\Big)M\Big(y-\sum_i z_i b_i\Big).
\]

It is nonzero at \(z=0\) and has total degree at most \(2k\). Its alternating sum on the Boolean \(t\)-cube is zero because every monomial misses a variable. Consequently some nonempty subset preserves nonvanishing at both new endpoints. Testing the at most \(2^t-1\) subsets works in every characteristic. This argument uses degree in the physical coordinates. A bit of a digit after binary carries can have a different degree.

Discard zero-physical blocks. From any \(t\) remaining blocks choose a nonempty mark-preserving subset and write \(g\) for its sum. Conformality gives \(g\ne0\). If \(h\cdot g>0\), then \(x+g\) strictly exceeds the maximum over foreign words, is still eligible, and must be native. If \(h\cdot g<0\), use \(y-g\). The nonzero score excludes the zero word. If \(h\cdot g=0\), return \(g\) whenever \(q(g)\le B\).

If this last \(g\) has \(q(g)>B\), set its selected blocks aside and continue using the original endpoints. Disjoint conformal sums have nonnegative mutual inner products, so the sum of their squared norms is at most \(q(\delta)\le4B\). At most three disjoint sums can be set aside. Fewer than \(t\) nonzero blocks may be left at the end. Thus an unsuccessful first phase proves

\[
                   \|\delta\|_1\le(4t-1)K_0 .
\]

## Balancing the remaining difference

Rewrite \(\delta\) as \(\|\delta\|_1\) signed unit steps and partition them into minimal blocks of score change zero. The one-dimensional Steinitz bound gives length at most \(2W'+1\) per block. Let \(b_j\) now denote their physical sums. They are conformal, and

\[
       V=\sum_j\|b_j\|^2\le(2W'+1)\sum_j\|b_j\|_1
          =(2W'+1)\|\delta\|_1 .
\]

Assign each block independently to one of \(m=4t\) colors. If \(G_i\) is a color sum, the expected value of \(\sum_i\|G_i-\delta/m\|^2\) is \((1-1/m)V\). Choose colors deterministically by conditional expectations. With partial sums \(S_i\), remaining total \(R\) and remaining squared-norm sum \(V_R\), the conditional expectation is \(\sum_i\|S_i+R/m-\delta/m\|^2+(1-1/m)V_R\). Trying all colors for the next block preserves the bound using rational arithmetic.

For every nonempty subset \(I\) of the first \(t\) colors, its physical move has the form

\[
 g=\lambda\delta+u,\qquad \lambda=|I|/m\in[1/(4t),1/4],
 \qquad \|u\|\le\sqrt{tV}.
\]

Assume \(\sqrt{tV}\le\sqrt B/(32t)\). Since \(\sqrt B<\|\delta\|\le2\sqrt B\), all these \(g\) are nonzero and have \(q(g)<B\). The squared norm at \(x+\lambda\delta\) is at most \(B-\lambda(1-\lambda)q(\delta)<B(1-3/(16t))\), and the same estimate holds at \(y-\lambda\delta\). Adding an error of norm at most \(\sqrt B/(32t)\) increases squared norm by at most \(B(2/(32t)+1/(32t)^2)\). Both perturbed points therefore lie in the ball. Each color has score change zero. Apply the mark test to these \(t\) colors and return the strict improvement or the zero-key move as above.

The actual inequality \(1024t^3 V\le B\) can be tested without a radical. In the unresolved first-phase case \(V=O(t(W+1)^2\sqrt B)\), so this inequality holds for \(B\ge C_0 t^8(W+1)^4\) for an absolute \(C_0\). If it fails, direct search over the original ball costs at most \((2n+1)^B\) times polynomial verification cost, since \(\|z\|_1\le q(z)\) for integral words. This branch can certify that the original cap is empty. At the true minimum it necessarily returns a witness.

## Uniqueness of the foreign maximum at a large first shell

Suppose \(B=\mu(P)\) and the mark is over \(\mathbb F_p\). Replace it by \(M'(x)=M(x)e(x)\). Its nonvanishing selects precisely the original marked foreign words. Put \(t'=2\deg(M')+1\), and suppose two of these words tie at the maximum. Then \(B\le q(\delta)\le4B\). In the slot proof, every subset preserving both \(M'\) marks must have \(h\cdot g=0\), because either sign of a nonzero change would give a strictly higher **foreign** word. A nonzero such \(g\) has \(q(g)\ge B\). Set it aside even if equality holds. There are at most four disjoint groups, and \(\|\delta\|_1\le(5t'-1)K_0\). The balanced construction applies also when \(q(\delta)=B\): it gives nonzero moves of squared norm **strictly** below \(B\), with both perturbed endpoints in the ball. Some subset preserves both \(M'\) marks, hence has zero lift and is native. This contradicts the definition of \(B\). In particular \(B\ge C_1(t')^8(W+1)^4\), for an absolute sufficiently large \(C_1\), rules out the tie.

There is a corresponding statement for an affine mark over a small prime field \(\mathbb F_\ell\) distinct from \(\mathbb F_p\). In each phase add one dummy operation to cancel the change \(M(y)-M(x)\) modulo \(\ell\); it has zero cost, score and physical value. Track the mark residue in minimal zero-block decomposition. The partial-sum proof multiplies the two-dimensional block-length bound by \(\ell\). Set aside the one block containing the dummy operation. Every other block leaves both \(\mathbb F_\ell\) marks unchanged. On these use the three-color-variable Boolean test on \(e(x+g)e(y-g)\) over \(\mathbb F_p\). The slot argument gives \(\|\delta\|_1=O(\ell(W+1)\sqrt B)\). In phase two the block-length bound is \(\ell(2W'+1)\). Dropping the dummy block changes the total physical move by a vector \(b_0\) of norm at most this bound. The error around \(\lambda\delta\) in the balance estimate is now at most \(\sqrt{3V}+\|b_0\|/4\), with \(V=O(\ell^2(W+1)^2\sqrt B)\). For \(B\ge C_2\ell^4(W+1)^4\) the same strict contradiction follows. This includes affine marks on coordinate parities. Direct uses of the Boolean mark identity require one common field.

## Acquiring scale ratios

For one physical slice and chart let \(F_a(X)\) be the Laurent polynomial over \(\mathbb F_p\) formed by adding \(a\cdot\phi(x)\,X^{h\cdot x-pj}\) over its foreign words. Here \(\phi\) is a supplied vector of \(r\) physical-coordinate polynomials of degree at most \(k\). In particular \(\phi=(1,x)\) uses \(r=n+1\) and \(k=1\). With \(p>2\sqrt B\) these features distinguish every physical word. Analogous linear masks on coordinate parities work over \(\mathbb F_2\). The set of nonzero coefficients may include cancellations.

For a supplied mask, maximize the signed key over words with nonvanishing mark. Obtain its first two distinct maximizing witnesses when tied. If no marked foreign word exists, \(F_a=0\). A unique maximum gives the true leading degree and coefficient. A tie invokes the preceding decision procedure. Thus no search through consecutively canceled degrees is needed.

Here is a transfer with polynomial dependence on \(\log p\) for the \(\mathbb F_p\) version. For each prefix energy and score store the monomial vector through degree \(k+1\) of each candidate prefix. Give prefixes a total priority by their signed objective with lexicographic tie-breaking. Retain two disjoint greedy bases, each obtained by scanning its remaining candidates in descending priority and retaining a linearly independent family. A discarded vector is spanned in **each** basis by earlier vectors. Every linear functional nonzero on that discarded vector is nonzero on at least two distinct earlier retained vectors. For a fixed suffix the function

\[
             x_{\rm pre}\longmapsto M(x)\,e(x)
\]

is a polynomial of degree at most \(k+1\) in the prefix coordinates. It is a linear functional of the stored monomials. Appending the same suffix preserves objective order and lexicographic ties. Therefore neither of the top two eligible full words can have a discarded prefix. Propagating the retained records forward computes the top two overall. The maximum vector dimension is \(\binom{n+k+1}{k+1}\), the energy range is \(B+1\), and each partial score has absolute value at most \(BW'\). For binary affine parity marks a separate one-bit mark state and \(O(B+1)\) largest distinct integer sums per state also work for centered native lifts. Retain two distinct witnesses per sum. Their attainable interval contains \(O(B+1)\) multiples of \(p\), so skipping these at output preserves the first two witnesses at a tied foreign endpoint. The large-prime monomial transfer works without a numerical residue table.

To find all possible leading degrees of the image \(a\mapsto F_a\), query a basis of the mask space, choose the largest reported degree, and restrict to the kernel of its leading coefficient before repeating. Coefficients on smaller-leading polynomials at this degree are zero. Each restriction costs one dimension and each mask that first leaves the nested kernels has its leading degree recorded at that step. Thus each chart costs \(O(r^2)\) endpoint queries and supplies at most \(r\) possible leading degrees unless an original decision already returned.

Consider two prescribed charts on the **same** slice with a relation \(F_{1,a}(X^v)+F_{2,b}(X^u)=0\) at positive coprime integer scales. If both Laurent polynomials are nonzero, their leading degrees \(y,z\) are nonzero modulo \(p\) and satisfy \(v y=u z\). Trying the at most \(r^2\) positive ratios \(y/z\) covers every such relation. The case of two zero polynomials is handled in the single-chart kernels. This bound covers signed degrees of either sign. Replacing a signed key by its absolute value, or translating a chart by \(pj\), changes which identities one is testing.

For centered \(h\), fit the whole relation space at each ratio by evaluating ordinary digit transfers at random nonzero extension-field points and supplying monomials for the possible native multiples in each chart. There are \(O(B+1)\) such templates per chart. The two scales are \(p\)-units, so foreign exponents cannot meet the templates. Shift the combined Laurent polynomial to a polynomial of degree \(D\) with polynomial bit length. For \(c\) unknown base-field coefficients, one evaluation in an extension of size \(>p^cD/\epsilon+1\) loses a false relation with probability at most \(\epsilon\) after union bounding the nonzero residual polynomials. Equivalently use multiple independent smaller-field evaluations. Expand the equations in a base-field basis and solve by ordinary elimination. Transfer of each degree-\(k\) polynomial feature uses its monomial expansion, weighting its digit factors. Charge the field bit lengths and split the error across attempted ratios. Physical verification checks any proposed lattice word. [Integer-lift transfer](ISOLATED_SHELL_READOUT.md)

At \(B=\mu(P)\), a bounded random signed score isolates one native word at a positive score with constant probability using \(W=O(\log n)\). All admissible scores can be tried. Consequently original signed endpoints and hidden two-chart scales in this model can be acquired from input data within a quasipolynomial budget. The remaining coverage question is whether the chosen gauges supply enough independent equations or an affordable exchange on at least one winning slice. A relation among three or more scaled charts can cancel leading terms **between** charts; the single-chart exchange proof above uses a common physical objective for its two endpoints. [Isolation proof](LOW_WEIGHT_SHELL_ISOLATION.md) and [multichart scale search](RECIPROCAL_SCALE_ACQUISITION.md)

## Three charts

Suppose \(\sum_{g=1}^3 F_{g,a_g}(X^{u_g})=0\) is an identity with all three polynomials nonzero and positive scales. Normalize to integer scales with no common divisor, and suppose each is prime to \(p\). The sum can vanish only if at least two of the scaled leading exponents coincide. Trying the individual endpoint lists acquires this first scale ratio. There are two ways to acquire the second ratio without computing the leading exponent of the merged pair.

* Apply the endpoint theorem with reversed objective to obtain each polynomial's trailing exponent. If two charts tied at the top and two tied at the bottom can be chosen to give two different pairs, these edges connect all three charts and determine both ratios. Trying the two edges costs \(O(r^4)\) proposals. The case missed by this argument has the same two charts alone sharing both extremes, with the third strictly between their extremes.
* Suppose the possible residues of the third-to-first and third-to-second scale ratios modulo \(p\) belong to a known list of size \(L\). For example, writing \(h_g\bmod p=\kappa_g e\), equality of the effective multipliers \(u_g\kappa_g\bmod p\) supplies these residues from the chart data. Choose a leading exponent \(z\) of the third chart from its list. Its scaled coefficient must meet at least one nonzero coefficient of one of the other charts, say at signed key \(d\) of chart \(i\). The equality \(u_3z=u_i d\) requires \(d\equiv(u_3/u_i)z\bmod p\). On a centered native chart the attainable signed-key interval has length \(O(pB)\), irrespective of its center. Hence there are only \(O(B+1)\) possible integers \(d\) per modular ratio. Try every positive candidate \(d/z\) and fit the resulting full identity space as above. No interior coefficient or marked word at \(d\) has to be supplied. This covers every identity satisfying the modular-ratio list, including the strictly nested case. The first two endpoint choices, the third exponent and this last enumeration cost \(O(r^3 L(B+1))\) proposals up to a constant for assigning charts to roles.

The first argument is independent of modular alignment. The second covers aligned three-chart identities on any input in this native setting. An arbitrary modular ratio can still have \(p-1\) possible values.

## Finite checks

The objective row itself can also vary over an entire low-dimensional family. A balanced transfer computes the endpoint patterns of all mixtures of a supplied row family, including equality faces. There is an input-dependent product-tensor version indexed by the conductor levels. [Continuous objectives](CONTINUOUS_WINDOW_ENDPOINTS.md) and [tensor windows](TENSOR_WINDOW_EXPOSURE.md)

The unit-slot replay checks endpoint DPs against enumeration and checks minimal zero blocks by independent subset search. The balancing replay uses \(n=4,p=17,\omega=2,B=5\), \(h=(1,2,4,8)\), score row \((1,2,1,5)\), and mark \(x_0+2x_1\ne0\bmod 5\). The marked slice at score \(-3\) has signed foreign heights \(-9,-6,-3\). The top two words are \((-1,1,1,-1)\) and \((1,-2,0,0)\), whose difference costs 15. The score-zero move \((1,0,-1,0)\) brings the second word to the native word \((0,-2,1,0)\) of minimum energy five. This finite case uses directly checked inequalities; the asymptotic sufficient variance bound is larger than its cap. [Unit-slot checks](../code/experiments/endpoint_unit_exchange.py) and [balancing checks](../code/experiments/endpoint_balanced_exchange.py)

The prime-field prefix implementation agrees with exhaustive enumeration on 24 top-two queries for constant, linear and quadratic marks. One example needs the second independent basis to retain the second eligible word. A 64-bit split prime with 334-bit signed keys exercises large written heights without allocating a residue table. [Ranked prefix transfer](../code/experiments/signed_endpoint_representatives.py)

For the same lattice, the winning score \(-x_0-x_1=2\) isolates \((0,-2,1,0)\) in a 19-word slice. Reduction of the integer histogram exponents modulo \(p\) gives a necessary linear system for every pair of lifts and positive \(p\)-unit scales. Exhaustive linear algebra over both \(\mathbb F_2\) and \(\mathbb F_{17}\) finds no informative pair source for the affine physical features on this slice. On the different winning slice \(-x_0=2\), an actual integer-scale binary identity gives source \(1+x_2+x_3\). The difference between these two outcomes concerns the choice of score even on a fixed input. [Exact source-rank replay](../code/experiments/signed_scale_source_rank.py)
