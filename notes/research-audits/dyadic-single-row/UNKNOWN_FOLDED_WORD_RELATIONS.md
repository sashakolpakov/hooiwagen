# Searching for an unknown relation among conjugates of a physical word

Alexander Kolpakov

On an input of any fixed marked module rank, one can search all affordable words for a relation with unknown Gaussian rational coefficients of unrestricted height among specified polynomial expressions. The expressions use several consecutive Galois conjugates and can involve every original module track. The following algorithm produces the original words and compares their physical energies. Its cost is quasipolynomial under the stated size bounds. Existence of a winning relation depends on the expressions used.

## Packing all the tracks

Let \(n\) be the source field degree. Use the canonical prefix and equivariant primary frame \(A\) at the incumbent \(U\). Every word through \(U\) survives. On the prefix \(A\) is square, integral and rationally invertible, with \(\|Ax\|^2\le hq(x)\) and \(hU\) numerically polynomial in the surviving dimension \(rn\). This uses the existing fixed-rank quantum quasipolynomial preprocessing. Any supplied injective integral chart with a polynomial numerical reading budget also suffices. [Prefix and primary frame](../../PRIMITIVE_PAIRED_FRAMES.md) · [Tight equivariant readings](../../TIGHT_ORBIT_READINGS.md)

Let \(r'\) be the least power of two at least \(r\), \(N=r'n\), \(\xi=\zeta_{2N}\), \(K'=\mathbb Q(\xi)\) and \(R'=\mathbb Z[\xi]\). Embed \(\zeta_{2n}\mapsto\xi^{r'}\). For the integral reading lanes \(u_j\) define
\[
 z(x)=\sum_{j=0}^{r-1}\xi^j u_j,\qquad C=\lceil hU\rceil .
\]
The coefficient positions are disjoint, so \(q_0(z(x))=\|Ax\|^2\le C\). The inverse checks the unused lanes, solves with \(A\), and checks integrality and the exact original energy. The packing places no ideal or field-extension assumption on the original module. Use ordinary fixed-dimensional lattice algorithms for \(N<4\).

## Eliminating the unknown coefficients

Let \(\sigma(\xi)=\xi^5\) with fixed field \(E=\mathbb Q(i)\) and order \(f=N/2\). Give \(M\) explicit polynomials over \(K'\) in \(T_0,\ldots,T_{b-1}\). Their construction, including any use of the written Gram, must be charged. Search for a subset of size at most \(s\) whose members are independent over \(E\) as formal polynomials and become dependent over \(E\) at \((z,\sigma z,\ldots,\sigma^{b-1}z)\).

For each independent subset \(F_1,\ldots,F_t\), extend \(\sigma\) to an automorphism \(S\) of \(K'(T_j:j\in\mathbb Z)\) with \(ST_j=T_{j+1}\). Form the difference determinant, also called a Casoratian,
\[
                  H=\det[S^aF_j]_{0\le a<t,\;1\le j\le t}.
\]
The fixed field of \(S\) is \(E\). A shift-invariant rational function belongs to two fields on disjoint finite sets of independent indeterminates after a sufficiently long shift, hence belongs to \(K'\). In any difference field the displayed determinant vanishes precisely for dependence over its fixed field. For the converse divide row \(a\) by \(S^a F_t\) to make its last entry one. Successive row differences reduce the determinant to the corresponding smaller one for \(S(F_j/F_t)-F_j/F_t\). A fixed-field dependence among these differences makes a nontrivial combination of the ratios constant. This gives induction, with zero columns handled directly. Apply the criterion formally and then at \(z\) in \(K'\). The polynomial \(H\ne0\) uses \(w=b+t-1\) consecutive slots, and its specialized value vanishes exactly when the evaluated subset loses rank. One recovers a witnessing relation by linear algebra at each accepted word.

## Classical root recovery in the packed chart

Suppose each feature has total degree at most \(k\ge1\) and \(w\le f\). Choose a prime \(P\equiv5\bmod 2N\) exceeding \(\max(4C,tk,5)\). The power-of-two progression argument gives \(P=\operatorname{poly}(N+C+tk)\) with search time polynomial in this numerical bound. Write \(P=\pi\bar\pi\) in \(\mathbb Z[i]\), for instance by a search for two squares. The residue degree of \(P\) in \(K'\) is \(f\). The ideal \(\pi R'\) of norm \(P^f\) is therefore prime, and its Frobenius is \(\sigma\). [Auxiliary prime construction and specialization](FOLDED_PHYSICAL_WORD_DECODING.md)

Divide the coefficients of \(H\) by their common local power of a uniformizer to obtain a nonzero reduction \(H_0\). The ordinary polynomial \(H_0(T,T^P,\ldots,T^{P^{w-1}})\) is nonzero by base-\(P\) expansion, of degree at most \(tkP^{w-1}<P^f\). Use modular powering, gcd with \(T^{P^f}-T\), and finite-field factoring to list all residue roots, including those of an inseparable polynomial. Each genuine word gives one of these roots.

For a residue root take any integral lift \(v\). Since \(\pi\bar\pi=P\), multiplication by \(\pi\) is a \(\sqrt P\)-similarity for the coefficient metric. If \(z\) is an affordable representative, every coefficient of \(z/\pi\) is strictly below \(1/2\) in absolute value. Thus the sole candidate is
\[
             v-\pi\,\operatorname{round}_{\rm coeff}(v/\pi).
\]
This is ordinary rational arithmetic. Test the relation, coefficient cap, inverse chart, and source energy. Every failed residue trial is included in the cost. This stage uses classical computation after the initial frame.

For \(M\), terms per feature, and numerical \(k,C\) polynomial in \(n\), and \(b+s=O(\log n)\), at most \((M+1)^s\) supports are tried. Symbolic independence is rational linear algebra over \(E\). Determinant expansion uses at most \(t!\) times the product of feature term counts. After common denominators are cleared, coefficient bit growth is polynomial in the written input and \(t,N\), including the logarithm of the number of summands. The univariate degrees and the total expansion are \(\exp(O_r(\log^2 n))\). Finite-field factoring is zero-error expected polynomial in the expanded representation. These bounds prove the claimed cost including physical readout. A polynomial-size circuit of unbounded numerical degree has a separate expansion cost. Earlier projective-window work uses a Moore determinant for a local submodule. Here unknown coefficients are eliminated directly from global physical features. [Local projective windows](../../FROBENIUS_PROJECTIVE_WINDOWS.md)

The packed stage can be deterministic at the same cost. The residue field is explicitly \(\mathbb F_P[T]/(T^f-i_0)\) with \(i_0=i\bmod\pi\). The quotient is a field since \(\pi R'\) is prime. For the squarefree split gcd \(D(T)\) obtained above, compute \(\operatorname{Tr}(e_j T)\bmod D(T)\) in its quotient algebra, as the sum of Frobenius powers, for every element \(e_j\) of a residue-field basis over \(\mathbb F_P\). Successively split the factors by gcd with \(\operatorname{Tr}(e_j T)-a\) for every \(a\in\mathbb F_P\). Trace duality separates any two distinct roots. This costs polynomial time in \(P,f,\deg D\), and \(P\) is already charged numerically. The algebraic independence test uses the classical Casoratian criterion and the folded Wronskian method. [Hendriks and Singer, Appendix A](https://singer.math.ncsu.edu/papers/finite.pdf#page=15) · [Guruswami and Kopparty, Lemma 12](https://www.math.toronto.edu/swastik/subspace-designs.pdf#page=8)

## Making the features independent of the reading chart

The coefficients of a physical word relative to known source vectors can enter the feature test without paying for their numerical denominators. In the prefix compute \(r\) field-independent source anchors \(a_1,\ldots,a_r\) with \(q(a_i)\le \Phi_{rn}^2(rn)^2U\). These are selected by field elimination from the independent vectors already priced for the paired-frame construction. Indeed the prefix has \(\lambda_{rn}(L)\le rn\sqrt U\) by dual transference. Every coefficient of every lane of \(A a_i\) has polynomial numerical magnitude. [Source anchors and their heights](../../PRIMITIVE_PAIRED_FRAMES.md#a-small-equality-for-the-pair)

Write \(P_A=[A a_1,\ldots,A a_r]\) as an \(r\)-by-\(r\) matrix of ring elements, \(D_A=\det P_A\ne0\), and \(m_A(x)=\operatorname{adj}(P_A)Ax\). Pack the \(r\) integral lanes of \(m_A(x)\) by the same map to obtain \(z'(x)\). For fixed \(r\), the coefficients of \(D_A\) and \(z'(x)\) are polynomially bounded at the original cap. More explicitly, if all input lane coefficients are bounded by \(H\), each Cramer numerator has coefficients at most \(r! n^{r-1}H^r\) by negacyclic multiplication. This gives a public polynomial replacement for \(C\) and charges every source candidate, even a failed one.

The element \(z'(x)/D_A\) packs the coordinates of \(x\) in the source basis \((a_i)\). Under any change of reading frame \(A\mapsto VA\), \(V\in\mathrm{GL}_r(K)\), the Cramer numerators and \(D_A\) scale by the same \(\det V\). Consequently a specified dictionary evaluated on \(z'(x)/D_A\) describes the identical set of source words for every such reading frame. For computation substitute \(T_j/\sigma^j(D_A)\) into its features and run the preceding algorithm on the integral \(z'\). This substitution preserves formal independence over \(E\), degree and support size. All denominators are handled in binary, including when a chosen auxiliary prime divides them. Reverse the packing by recovering the original lanes as \(P_A m_A(x)/D_A\) and applying the inverse primary chart. The short anchors can be chosen using the written Gram; there is no requirement that any anchor already be shortest. The conclusion is invariant for the chosen physical anchors. Coverage can still depend on which anchors and features the source supplies.

One exact rank-two matrix check used \(X^4=-1\), anchor columns \(P=\left(\begin{smallmatrix}1+X&2\\1&3+X\end{smallmatrix}\right)\), and reading change \(V=\left(\begin{smallmatrix}1&X\\1&X+6+X^2\end{smallmatrix}\right)\). PARI gives field norms \(196\) and \(268324\) for \(\det P\) and \(\det(VP)\). Both the denominator and the complete Cramer map scale by \(6+X^2\), as verified by the exact matrix identity \(\operatorname{adj}(VP)V=(6+X^2)\operatorname{adj}(P)\). Back substitution gives the identity matrix for the original two lanes.

## A dense word and the coverage condition

For \(N\ge16\) the element \(z=2/(1-\xi)=\sum_{j<N}\xi^j\) uses every coefficient, with \(q_0(z)=N\). Setting \(X=z,Y=\sigma z\) gives \([X^5-(X-2)^5]Y-2X^5=0\). The six independent features \(X^5,Y,XY,X^2Y,X^3Y,X^4Y\) acquire a Gaussian relation. At \(N=16\) exact PARI arithmetic gives rank five with kernel generated by a vector proportional to \((-1,16,-40,40,-20,5)\). At \(P=101=10^2+1\) the residue degree is eight. A separate rounding check from \(z+(10+i)(2-\xi+3\xi^2)\) returns \(z\) of squared norm 16. These checks exercise the relation and completion. The full finite-field polynomial was not factored in this example. The marked ideal \(zR'\) with metric \(q_0(x/z)\) makes the example shortest and is isometric to the cube.

An end-to-end test used two degree-four source tracks with the coefficient metric, packed degree eight, cap eight and \(P=37\). For the three features \(X,Y,XY\) the residue determinant has explicit Frobenius-linear root sets after inversion. Enumerating them gave 4,033 distinct residue roots including zero. All were rounded and checked in the original two tracks. The 433 accepted words agreed exactly with a separate enumeration of all 21,697 source words through the cap, including all 16 signed minima and the dense word of grade eight. The test used the identity reading frame and the specialized finite root equation. [Implementation, comparison and reproducible counts](folded-word-check/README.md)

Consider any starting tight chart of rank \(r\) as above, using raw packed digits. Change every lane by multiplication by the same
\[
              v=4an+\sum_{j<n} e_j\zeta_{2n}^j,\qquad
              a=3^r,\quad e_j\in\{-a,\ldots,a\}.
\]
All conjugate absolute values lie between \(3an\) and \(5an\). This gives another injective chart of constant distortion relative to the old one, preserving polynomial coefficient budgets and zero padding. It changes each packed word to \(vz(x)\). For fixed nonzero \(x\) all \((2a+1)^n\) images are distinct. At a common polynomial upper cap, a precommitted quasipolynomial bank of tests of the sizes above lists only \(\exp(O_r(\log^2 n))\) integral words in \(R'\), regardless of the heights of the relation coefficients. The physical source has at most \(3^{rn}\) shortest words by disjoint-ball packing. A uniform change therefore misses the entire winning shell with probability at least
\[
       1-\left(\frac{3^r}{2a+1}\right)^n\exp(O_r(\log^2 n)).
\]
This holds even when the source has a large normalized minimum. It concerns dictionaries fixed across the chart changes. The algorithm can calculate features from the Gram and the actual chart. A uniformly priced choice guaranteeing a relation at one shortest vector remains open.

The Cramer prescription above removes this chart effect for intrinsic features. On the free unary module there is also a limitation for precommitted intrinsic dictionaries around the old shortest shell. Take all old signed roots as anchors and use the published random Fourier endpoint and the segment from the ordinary cube. Every word beating a root on this segment has coefficient norm squared at most \(n^4\). For each fixed old root and fixed dictionary the root bound gives only quasipolynomially many potential words up to that cap. Each fixed nonroot in this set has probability \(\exp(-\Omega(n/\log n))\) of attaining the required low hot-coordinate average. Union over the full old shell and a quasipolynomial bank still gives this bound (with a smaller absolute constant). With the complementary high probability the endpoint has a shortest word cheaper than the roots, by the determinant estimate, and none of its shortest words has a listed relation in these old frames. This uses the existing rational rounding margin. It explains why a menu computed before the endpoint is known need not acquire a new minimum, even with the change-of-chart issue resolved. Features computed from the endpoint itself remain an available operation. [First-change construction and uniform tail](DENSE_FIRST_WALL_FRACTIONS.md#a-uniform-lower-tail-estimate)

