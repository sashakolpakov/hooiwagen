# Selecting a conductor line with an asymmetric tensor

Let \(K=\mathbb Q(X)\) have dyadic degree \(n\ge8\), with \(X\) of order \(2n\). Set \(Y=X^2,\ F=\mathbb Q(Y),\ E=\mathbb Q(X^4)\), and let \(\tau\) be the automorphism of \(F/E\) sending \(Y\) to \(-Y\). Write the physical word as \(f=a+Xb\) and \(u=(a,b)\in F^2\). A nonzero \(f\) determines a projective \(F\)-point. Its rotation \(Xf\) gives \(Ju=(Yb,a)\). In applications an input graph or several views cover words on an original threshold or shell. Their coordinate maps must refer to the same physical word, possibly after a known invertible change.

Use \(d\ge1\) ordinary copies of \(u\) and **one** conjugate copy. A single annihilating functional for
\[
               u^{\odot d}\otimes\tau u
                \quad\text{in}\quad
               \operatorname{Sym}^d_F(F^2)\otimes_F F^2
\]
gives a finite, computable menu of original \(F\)-lines under the coverage below. The homogeneous dimension is \(2d+2\). In the degree-eight replay the quadratic tensor has full rank four. The mixed cubic selects all four occupied lines.

## Acquiring and solving one equation

In an additive DAG keep a basis of actual partial-path evaluations of the monomials \(a^ib^j\), \(i+j\le d\), multiplied by \(1,\tau a,\tau b\). Their span is closed under additive translation of \((a,b)\), by binomial expansion. Extending the retained representatives and reducing their span computes the exact terminal span for all paths. The dictionary dimension is \(3(d+1)(d+2)/2\). Restrict to homogeneous bidegree \((d,1)\) at termination. Multiple graphs can contribute their intersection of terminal spans whenever each graph covers the target. Since a basis consists of genuine evaluations, coefficient bit lengths follow from the written path lengths and labels, the degree, and exact number-field arithmetic. The work is polynomial in these quantities, the graph size and \(d\). Every failed degree or graph trial counts.

Any proper resulting subspace supplies an equation in homogeneous binary forms \(N,D\) of degree \(d\),
\[
                        D(a,b)\,\tau a=N(a,b)\,\tau b .
\]
Compute their projective common factor and list its \(F\)-rational zeros \(S_0\), including infinity if appropriate. If one form is zero use the nonzero form for this factor. The remaining homogeneous pair determines a basepoint-free map \(R=[N:D]\) of degree \(e\). At a point \(z=[a:b]\) outside \(S_0\), the equation reads \(\tau z=R(z)\).

* For \(e\ge2\), the physical slope is a fixed point of \(R^\tau\circ R\), a rational map of degree \(e^2\). It differs from the identity by degree. The homogeneous determinant of its output with the input is a nonzero binary form of degree \(e^2+1\). Factor it over \(F\) and verify \(\tau z=R(z)\) at every candidate. Projective arithmetic includes poles and infinity. Coverage of the single orientation \(z\) suffices.
* For \(e=0\), the ordinary point is the conjugate of the constant value of \(R\).
* For \(e=1\), require that both \(z\) and \(Jz\) obey the original relation. Include \(S_0\) and \(J^{-1}S_0\). At the remaining sought points the reduced bilinear form vanishes on both orientations. Split its coefficient matrix into Hermitian and skew-Hermitian parts under conjugate transpose and divide the latter by \(Y\). At least one part is a nonzero Hermitian form \(H\). Its rotation pullback is independent of \(H\) over \(E\), since two pullbacks multiply \(H\) by \(-Y^2\), whose square roots \(\pm iY\) lie outside \(E\). The pair has at most two physical common zeros. In the chart \(b=1\), eliminate the single norm term \(z\tau z\). The remaining affine equation on the two \(E\)-coordinates of \(z\) leaves at most a quadratic if a norm coefficient is nonzero. If both are zero, include infinity and solve the independent affine equations. Check the points in the original relations. [Hermitian line readout](HERMITIAN_WALK_LINES.md)

Add \(S_0\) in every case. There are at most \(d-e\) such base points. A uniform bound on the number of proposed lines is \(2(d-e)+e^2+1\). All factorizations and evaluations have polynomial cost in \(d\), the field degree and input bit lengths, including coefficient growth of the composition. The quadratic Hermitian case uses the second orientation. The higher-degree conclusion comes from the unequal numbers of the two tensor factors.

For every proposed line, compute its saturated intersection with the original lattice and price it with the original metric. If every minimizing word and its rotation obey the equation, these children contain the entire minimum shell. Coverage of one minimizing word with the required orientations suffices to find one minimizer. At \(O(\log n)\) levels, uniformly quasipolynomial branching and costs per node, including failed branches and leaf solves, give quasipolynomial total cost. Exact leaf counts and unranking give a uniform shell state after deduplication; distinct \(F\)-lines at the same step are already disjoint away from zero.

## A four-conjugate symmetric-square test

View \(K\) as a four-dimensional \(E\)-space. Let \(\sigma X=iX\) generate \(\operatorname{Gal}(K/E)\), and set \(\iota=\sigma^2\). The ten-dimensional symmetric square has an explicit \(E\)-linear coordinate system
\[
 x^{\odot2}\ \longmapsto\
       (x^2,\ \sigma(x\iota x),\ x\sigma x)\in K\oplus F\oplus K .
\]
Polarization extends the map linearly. Over a splitting field the ten coordinates correspond to the four diagonal pairs of conjugates, the two opposite pairs and the four neighboring pairs. They are precisely the ten unordered pairs with repetition. Thus the map is an isomorphism over \(E\). On the first two summands scalar rotation acts by \(Y\), and on the last by \(iY\). Their relatively prime minimal polynomials are \(T^2-X^4\) and \(T^2+X^4\) over \(E\).

Compute and intersect terminal symmetric-square spans using degree-two translations in four \(E\)-coordinates. If each view covers the actual four rotations \(f,Xf,X^2f,X^3f\), intersect this common space with its four rotation images. The sought tensors survive. The resulting space \(M\) is rotation invariant because the fourth power is a scalar over \(E\). Projecting with the two coprime polynomials gives a direct sum \(M_+\oplus M_-\) of \(F\)-spaces. Their maximum dimensions are three and two, respectively.

Both projections of a nonzero true word are nonzero. If \(M_-\) is an \(F\)-line, choose any generator \(g\). For \(w=f\sigma f\) we know \(\zeta=\iota w/w=\iota g/g\). The unknown \(h=\iota f/f\) satisfies
\[
                  h\,\sigma h=\zeta,\qquad
                  \sigma^2h=h^{-1},\qquad h^2=\zeta/\sigma\zeta .
\]
Factor this last quadratic over \(K\), and take the \(F\)-kernel of \(\iota f=hf\) for each root. Each nonzero kernel is an \(F\)-line, since the ratio of nonzero solutions is fixed by \(\iota\). If \(M_+\) is an \(F\)-line, its first projection likewise prescribes the \(F\)-line of \(f^2\); dividing its conjugate by itself gives \(h^2\) directly. A zero required projection excludes the target.

Consequently **\(\dim_E M\le6\)** suffices for at most two original lines. Exceeding one in both \(F\)-dimensions already costs eight \(E\)-dimensions. At dimension eight the same readout still applies if \(M_-\) is deficient. A two-dimensional \(M_+\) can mix its square and norm coordinates in one relation, leaving this test inconclusive. This argument keeps the full quadratic tensor until the rotation components have been separated. [Rational and integral Galois tensor coordinates](TENSOR_ETALE_TRACE.md)

## Using an early input graph

The solver needs an input-priced additive source and a coverage argument. For instance, a signed-walk DAG built at the first prefix overflow can emit the rational inverse contribution of each reading digit at its physical slot. The map from these contributions to \(a,b\) is rational linear. The same polynomial transfer therefore works even when a formal path represents a fractional word. Grade counters, initial overlaps and signed terminal conditions must be paid. A single graph covering every signed rotation through the trial minimum suffices for all the tests above. For separately filtered graphs, verify coverage of the appropriate orientations before intersecting their spans. If every tested span is full, this procedure supplies no line cut. A native \(p\)-state counter is unnecessary merely to price the tensor on an existing graph. Constructing a small graph with the needed deficiency on every input remains open. [Complete windows at the first overflow](RECTANGULAR_PREFIX_OVERFLOW.md) · [Tensor ranks on enlarged native sublevels](DIAGONAL_TENSOR_SPAN.md)

There is also a rank test on unsymmetrized products. Suppose a sought word is represented in \(h\) factors by specified invertible semilinear maps into a \(k\)-space of dimension \(r>1\). Let \(U\) be a priced common span of their same-word decomposable tensors over \(k\). If \(\dim_k U\le h(r-1)\), each irreducible component of the rank-one locus in \(\mathbb P(U)\) has a factor whose projective image lies in a proper linear subspace. Over the algebraic closure, choose factor charts on a positive-dimensional component. If all factor images spanned their spaces, the \(r\) coordinate functions in each factor would span dimension \(r\) in the component's function field. The space of all products then has dimension at least \(1+h(r-1)\). To see this, expand in local parameters at a smooth point avoiding poles. In each space choose a basis with distinct lowest monomials by elimination. The sum of \(h\) finite exponent sets has size at least one plus the sum of their sizes minus one per set, by their translation-invariant ordering. Products with distinct lowest monomials are independent. This contradicts containment in \(U\). A point component has a proper factor span directly. This dimension argument is related to linear Kneser inequalities. [Bachoc, Serra and Zémor](https://arxiv.org/abs/1510.01354)

At fixed \(r,h\), use the rank-one minor equations to compute the components and their factor spans. Intersect each proper factor span with \(k^r\) by expanding its defining linear equations in an extension basis, then invert the appropriate factor map. This gives proper original subspaces even for positive-dimensional components. Construction of the same-word span, field arithmetic and pricing every candidate child remain part of the cost. The use of actual independent path representatives is related to representative families in linear matroids. [Fomin, Lokshtanov, Panolan and Saurabh](https://arxiv.org/abs/1304.4626)

## Native replay

The input is \(n=8,p=17,\omega=3\). Ordinary LLL supplies cap three. A coefficient-digit transfer on exact energy and the native syndrome modulo 17 retains actual representatives for the 18 translation-closed mixed-cubic features. Across eight sites it makes 1,416 offers, retains 1,272 basis insertions cumulatively, and reaches a largest state basis of 18. Native grades one and two are empty. At grade three the terminal basis has 16 representatives.

The \((1,1)\) homogeneous evaluation matrix has full rank four. The \((2,1)\) matrix has rank four of six. The program tries fixed integer combinations of its two annihilator rows until it gets a coprime degree-two map. Its fixed polynomial has degree five and five roots in \(F\). All five satisfy that single cubic equation; four satisfy both learned rows. The replay prices **all five** lines by testing 325 four-dimensional coefficient tuples with original congruence and energy. They return 32 minimum words on four occupied lines. A separate eight-dimensional enumeration then checks all 577 physical tuples through three and agrees word for word. This replay paid for all 17 residues. The LLL basis already contained a minimum. The higher tensor acquires the complete shell on an input where the quadratic equation test had full rank. Run the Python executable with SymPy and PARI/GP available. [Executable replay](../code/experiments/mixed_tensor_line_preparation.py)
