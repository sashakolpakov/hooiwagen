# Recovering all field lines near the second determinant slope

Alexander Kolpakov

Let \(R=\mathbb Z[X]/(X^n+1)\) for dyadic \(n\ge2\), \(K=\mathbb Q\otimes R\), and \(L\) a marked integral lattice of fixed \(R\)-rank \(r\ge2\). A written basis, positive rational Gram matrix, and isometric scalar mark suffice. Clear a common metric denominator, scaling all squared bounds along with the Gram. For a nonzero \(K\)-space \(W\), set \(L_W=L\cap W\) and
\[
            g(W)=\operatorname{covol}(L_W)^{2/\dim_{\mathbb Q}W}.
\]
Use the canonical filtration of the original lattice. Write \(s_1\le\cdots\le s_r\) for its squared normalized determinant slopes, repeating a block's slope according to its field rank. Define \(b_2=\sqrt{s_1s_2}\). The determinant polygon bounds \(g(W)\) from below by \((\prod_{i=1}^t s_i)^{1/t}\) at field rank \(t\). Indeed, intersect with the successive filtration spaces and project to their semistable graded quotients. Each nonzero projected lattice has covolume at least its quotient slope in length units raised to its dimension. Orthogonal projection and multiplication of covolumes give the bound by filling the smallest slope blocks first. In particular \(g(W)\ge b_2\) whenever \(t\ge2\). At \(r=2\), \(b_2=g(KL)\). For the two-track coefficient graph \(y=Hx\bmod Q\), this equals \(Q\) for any binary-written modulus \(Q\ge2\). [Canonical filtration and exact complexity](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/PaperDefs/P01/PartTwo.lean#L390)

**Line list.** Given a squared bound \(B>0\), put \(h=\max(0,\lceil n\log_2(B/b_2)\rceil)\). One can find all \(K\)-lines with \(g(U)\le B\) in zero-error expected quantum time
\[
             2^{O_r(h+\log^2(2n))}\operatorname{poly}(\beta).
\]
The algorithm returns saturated bases in the original lattice. It needs no shortest word, predicted direction, projective residue or factorization of the source modulus. Every nonzero word through \(B\) belongs to a listed line since its \(n\) scalar rotations generate a lattice of covolume at most \(q(w)^{n/2}\) by Hadamard. Saturation decreases covolume.

## Enumerating the projective residues at the required precision

Put \(\pi=1-X\) and \(\ell=h+1\). The quotient \(L/\pi^\ell L\) is free of rank \(r\) over \(A=R/\pi^\ell R\), a chain ring of order \(2^\ell\) with residue field \(\mathbb F_2\). A basis modulo \(\pi\) lifts to an \(A\)-basis by Nakayama and the equal orders. Compute it using integer normal forms for \(1-J\), including for a nonfree global input. Enumerate the free rank-one direct summands \(C\) of \(A^r\). Use the first unit entry as pivot and normalize it to one. There are exactly \((2^r-1)2^{(r-1)(\ell-1)}\) lines, by dividing the number of primitive tuples by the number of units. For each take the preimage \(L_C\subseteq L\) and compute its first canonical filtration term with the original metric. If it has field rank one, saturate in \(L\), filter by the original \(g(U)\le B\), and deduplicate. All index and slope comparisons use exact integer powers of Gram determinants. HNF bases have polynomial bit length since the added log index is \((r-1)\ell\).

For any field space \(W\), \(L/L_W\) is torsion-free over the Dedekind domain \(R\). Thus \(L_W\) is a direct summand locally at \(\pi\), and its actual image in \(L/\pi^\ell L\) is free of its field rank. For a sought line \(U\), its image is one of the enumerated \(C\) and \((L_C)_U=L_U\). For every space \(W\) of rank \(t\ge2\), at most \(2^\ell\) of its \(2^{\ell t}\) residues can lie in \(C\), so
\[
 [L_W:(L_C)_W]\ge2^{\ell(t-1)},\qquad
 g_{L_C}(W)\ge g(W)2^{2\ell(t-1)/(nt)}
        \ge b_2\,2^{\ell/n}>B .
\]
The minimal first term in this trial is proper and marked, by uniqueness of the ordinary canonical term and invariance under the mark. It must be a line. Two distinct lines in this trial with squared determinant scale at most \(B\) would span a rank-two space of scale at most \(B\), by the sublattice covolume bound and saturation. Hence the term is exactly \(U\). This proves coverage at equality as well. Earlier projective-window arguments price a supplied finite slope. Here the measured gap to the second slope pays for an exhaustive ramified residue list and isolates the literal line at every fixed rank. [Projective-window descent](../../PROJECTIVE_WINDOW_DESCENT.md) · [Dyadic projective readings](../../DYADIC_MINIMUM_RESIDUES.md) · [Recovering equality spaces](ALL_EQUAL_SLOPE_SUBSPACES.md)

## Pricing the physical words on the lines

Any two distinct listed lines satisfy \(g(U)g(V)\ge b_2^2\) by considering their span in \(L\). If a listed line has \(g(U)<b_2^2/B\), it is the only one: the entire search through \(B\) reduces exactly to this single unary section. This includes an empty-cap possibility. In every other case each listed line has
\[
       n\log_2(B/g(U))\le 2n\log_2(B/b_2)\le2h .
\]
If \(B<b_2\) and there is an eligible line, the single-section alternative necessarily applies.

On a unary section express the original form as \(\operatorname{av}(\alpha z\bar z)\) on a fractional ideal \(I\), with \(\operatorname{av}=\operatorname{Tr}/n\). The integral profile ideal \(P=\alpha I\bar I\) has \(NP=g(U)^n\). For the unary word search the cap may be rounded down in the cleared integral grading. At unary slack \(j=\lceil n\log_2(B/g(U))\rceil\ge0\), the correlation cover from polarization decoding lists all possible totally positive profiles \(\sigma\in P\) of mean at most \(B\) in \(2^{O(j+\log^2(2n))}\operatorname{poly}(\beta)\) expected quantum work. Use its fixed-parameter bounded-distance calls with complete lists and its large-slack alternative. The norm of the integral residual ideal \(D=(\sigma)P^{-1}\) is at most \(2^j\). The following deterministic finish also gives completeness for every profile, including rejection.

Factor this small numerical norm by trial division and decompose its primes in \(R\) using factorization over finite fields with polynomial cost in the numerical primes. Enumerate ideal divisors \(A\mid D\) and retain those with \(A\bar A=D\). There are at most \(ND\) divisors since \(e+1\le 2^e\le (NP_0)^e\) for each prime-power divisor \(P_0^e\). For each retained \(A\), use prescribed-generator search on \(AI\) with target \(\sigma/\alpha\), clearing denominators. A physical representative \(z\) yields \(A=(z)I^{-1}\) in this list. Conversely test the generator and include its \(2n\) root multiples. Any two generators with the same required square differ by a unit of absolute value one at every embedding, hence by a root of unity. This returns the complete nonzero physical ball on a line at price \(2^{O(j+\log^2(2n))}\operatorname{poly}(\beta)\). [Constructing the profile cover](../../POLARIZATION_DECODING.md) · [Ideal allocation and generator test](../../CORRELATION_ROUTE.md) · [Lenstra–Silverberg, Theorem 1.3](https://arxiv.org/abs/1706.07373)

Consequently, if \(s_1\ge b_2^2/B\), the line-list bound also pays for the complete physical ball through \(B\). This always applies on a semistable lattice for \(B\ge b_2\). It also applies whenever there are bounded words on two distinct field lines, even without an input certificate of that fact. On an arbitrary input one can instead pay unary slack measured from \(s_1\) on the sole exceptional line. This yields a uniform exact search bound \(2^{O_r(1+\log^2(2n)+n\log_2^+(\mu/s_1))}\operatorname{poly}(\beta)\) for the unknown squared minimum \(\mu\). Try integer budgets \(t=1,2,4,\ldots\) and caps \(\lfloor s_1\,2^{t/n}\rfloor\), using exact root comparisons after clearing the Gram denominator. At each budget all attempted unary searches have slack at most \(t\), and \(h\le t\). The first nonempty complete list contains a global shortest word. The mark and all conditioning tests use polynomially many written bits; only the number of projective residues and the permitted unary slack grow exponentially. At rank one use the unary procedure directly.

This is quasipolynomial on every fixed-rank input with \(n\log_2(\mu/s_1)=O_r(\log^2 n)\). On native graphs there are inputs with \(\mu/Q=\Omega(n)\), even at \(Q=n^2\). At a cap covering these minima the full projective enumeration has \(h=\Omega(n\log n)\). The argument gives no uniform bound of the requested order in that regime. [Native high-minimum graphs](NATIVE_GRAPH_HALF_PROJECTIONS.md)

## A native example with minimum strictly above the modulus

The earlier binary-form descent already solves the rank-two example below. Its rank-two result covers every fixed ratio below the square root of Euler's number when the cap is measured from the least squared determinant scale. The calculation here illustrates the number and the precision of ramified projective trials. [Earlier rank-two algorithm](../../BINARY_FORM_DESCENT.md)

Let \(n\ge8\) be dyadic. Take a dyadic \(s\ge\max(n^3,2^{15})\), let \(a_0\) be the least odd integer at least \((4s)^{1/3}\), and put \(a=a_0+2X,\ Q=s^2\). Define
\[
 V=\begin{pmatrix}s+a&-a^2\\1&s-a\end{pmatrix},
 \qquad H=(s+a)^{-1}\pmod {QR}.
\]
The inverse exists since \(s+a=1\bmod 2R\). The identity \(x-(s+a)y=-Qz_2\) for \((x,y)=Vz\) and \(\det V=Q\) show that the image of \(V\) is exactly the graph. The search receives only \(H,Q\).

At each embedding \(V-sI=(a,1)^{\mathsf T}(1,-a)\), of operator norm \(1+|a|^2<s/10\). Every input of coefficient grade at least two therefore maps to grade above \(1.62Q\). The two root axes have column grades
\[
 m_1=Q+2sa_0+a_0^2+5,\qquad m_2=Q-2sa_0+a_0^4+17a_0^2+20 .
\]
Here \(m_1<1.01Q\), and \(m_2-m_1=a_0(a_0^3-4s)+16a_0^2+15>0\). The first shell consists exactly of the \(2n\) root multiples of column one. Its lag-one correlation coefficient is \(2(s+a_0)\), so its profile is nonconstant.

The original lattice has one semistable block. For a saturated input line with two nonzero tracks, write \(I\) for its scalar ideal and \(c_1,c_2\) for the track multipliers. Superadditivity of the geometric mean gives \(g_{\rm cube}(U)\ge (N(c_1 I))^{2/n}+(N(c_2 I))^{2/n}\ge2\), since the projected ideals are integral. Transport by \(V\) gives scale above \(1.62Q\). Each local squared length of column one is at least \(1+(s+a_0-2)^2>Q\). For column two, \(|a|^4+|s-a|^2>Q\) since \(|a|\ge a_0-2,\ (a_0-2)^3>2s\), and \(|a|\ge\operatorname{Re}a\). Every proper marked line therefore has determinant scale strictly above the ambient scale \(Q\).

The Hermitian content ideal is \(2R\). It contains \(1+H\bar H\) and \(Q^2\). Since \(H=1+2b\), the first divided by two is \(1+b+\bar b+2b\bar b\), a unit at \(1-X\). All graph pairings belong to \(2R\), and \(Q^2\) excludes odd prime divisors. Thus the old content slack is at least \(n\log_2(Q/2)\), whereas \(n\log_2(\mu/Q)=O(ns^{-2/3})\).

For \(n=8,\ s=2^{18}\) the exact values are \(a_0=103,\ Q=68{,}719{,}476{,}736,\ m_1=68{,}773{,}489{,}014,\ m_2=68{,}778{,}206{,}326\). At \(B=m_1\) one has \(h=1\), giving six projective residues. Using the lift of \(H\) with coefficients in \([0,Q)\) and coordinates \((x,(y-Hx)/Q)\), the two columns reduce modulo \((1-X)^2\) to \((1,1)\) and \((1,0)\). They occupy different trials. The doubling search reaches the minimum at its first budget.

## A rank-two check using a single complex embedding

Put \(m=n/2,\ g=g(KL)\) and \(A=\max(1,\lceil(B/g)^m\rceil)\). At one conjugate pair of embeddings use coordinates orthonormal for the input Hermitian metric. In each of the two affine charts of the complex projective line, slopes of modulus at most one can be covered in chordal distance \(1/(8A)\) by \(O(A^2)\) points. A square mesh of spacing \(1/(16A)\) on the coordinate square suffices. Multiply the metric eigenvalues along each grid line and its orthogonal complement by \((8A)^{-1}\) and \(8A\), respectively. Use the conjugate deformation at the conjugate place and the original metrics elsewhere. The ambient determinant stays fixed. On any line within the stated distance, the local squared length changes by a factor at most \(1/(8A)+8A/(8A)^2=1/(4A)\). Hence for every eligible line some trial reduces its determinant scale divided by the ambient scale to at most \(4^{-1/m}\).

An exact rational metric suffices. Compute the embedding transforms and a positive square root of the local metric to rational accuracy, then the real Gram of each deformation to relative Loewner error \(1/(16n)\). Trace and determinant give polynomial-bit upper and reciprocal lower eigenvalue bounds for the input Gram, and the deformation changes them by factors of at most \(8A\). An explicit field basis and its rational inverse have polynomial bit representations by exact linear algebra. Fourier evaluation, root isolation and matrix arithmetic thus need polynomially many precision bits in the input and \(\log A\). Average the resulting rational Gram over the mark group to recover exact invariance with the same relative error. The extra line-to-ambient ratio is at most \((1+1/(16n))/(1-1/(16n))<4^{1/m}\). The target remains strictly below the ambient scale, so its line is the unique marked first term. Filtering in the original metric gives all eligible lines. The finite-place construction also works in higher fixed rank.

## Determinants and occupied lines just above the modulus

In a native two-track graph let \(v,w\) be independent over \(K\), with both grades at most \(B\). The determinant reading \(z=\det(v,w)/Q\in R\) is nonzero. Writing \(A(z)=\operatorname{av}|\sigma z|\), one has \(A(z)\le B/Q\) by Cauchy–Schwarz. For \(B\le2Q/\sqrt3\) every such \(z\) is a signed power of \(X\). Consequently any two independent words in this window already form an \(R\)-basis of the graph, by their determinant in the free graph coordinates.

Here is an elementary gap proof. Extend the coefficient tape to a function \(f\) on the cyclic group of order \(2n\) by \(f(j+n)=-f(j)\). Its Fourier algebra norm is \(A(z)\), with Fourier coefficients normalized by \(1/(2n)\). Under the proposed cap \(\|f\|_\infty\le A(z)<2\), so nonzero entries are signs. If the support is not a coset, it contains \(a,b,c\) with \(a-b+c\) outside. Rows \(b,c\) and columns \(0,b-a\) of the matrix \(f(i-j)\) give a three-of-four pattern. Flipping row and column signs normalizes its three entries to \(+1\). Its entrywise product with the orthogonal reflection
\[
 T=\begin{pmatrix}1/\sqrt3&\sqrt{2/3}\\ \sqrt{2/3}&-1/\sqrt3\end{pmatrix}
\]
has top eigenvalue \(2/\sqrt3\), with unit eigenvector \(u=(\sqrt{2/3},1/\sqrt3)\). A single Fourier character contributes a matrix of the form \(D_1 T D_2\) after masking the test by that character, where the diagonal entries are unit phases including the sign flips. Hence \(|u^*D_1 T D_2u|\le1\). Equality would require the second component of \(T D_2u\) to have modulus \(1/\sqrt3\), or \(|2-\exp(i\theta)|/3=1/\sqrt3\). The ratio of the two column phases would then have order six, impossible for these dyadic characters and real signs. Summing the Fourier terms gives \(2/\sqrt3<A(z)\) for noncoset support.

A nonempty support coset is invariant under the half-turn by antisymmetry. Translate and restrict to its subgroup. The Fourier algebra norm is unchanged because each Fourier magnitude is divided by the index and repeated that many times on extending the translated function by zero. On a subgroup of order at least four, anti-periodicity allows only odd frequencies, all in nonreal conjugate pairs. The normalized square norm on this subgroup is one. Parseval and pairing equal magnitudes then give Fourier algebra norm at least \(\sqrt2\). Thus the support has order two, which is exactly the asserted signed monomial.

There is also a cap on the number of occupied field lines. At the \(m=n/2\) complex places, let \(\theta_\sigma\) be the principal angle between the projective images of two chosen words on distinct lines. Taking the geometric mean in the squared determinant identity, the integral nonzero \(z\) has absolute norm at least one. The geometric means of the embeddingwise squared lengths of \(v,w\) are at most their grades. Consequently \(\operatorname{av}\sin^2\theta_\sigma\ge (Q/B)^2\). At each place map each unit line vector \(p\) to \(\sqrt2(pp^*-I/2)\), a unit vector in the three-dimensional real space of traceless Hermitian matrices. Concatenate with scale \(1/\sqrt m\). The resulting unit vectors have pairwise inner products at most \(1-2Q^2/B^2\). Nonnegativity of the squared length of their sum bounds the number of occupied lines, for \(B<\sqrt2\,Q\), by
\[
        \left\lfloor 1+\frac{B^2}{2Q^2-B^2}\right\rfloor .
\]
For \(B<Q\) there is at most one line, also directly by the norm of the determinant. Counting these lines leaves the cost of locating an occupied line from the input. A supplied short anchor permits deterministic enumeration of every off-line word at \(B=O(Q)\). [Exterior readings and their affine fibers](ABOVE_MODULUS_EXTERIOR_FOURIER_SEARCH.md)

## What the first levels reveal on graphs with high minimum

There are native graphs at \(Q=n^2\) for which every finite-index marked sublattice \(T\subset L\) with \([L:T]<(9/8)^n\) has a single canonical filtration block. The native high-minimum estimate gives \(\mu(L)>nQ/(\pi_{\rm circ}e)\) with probability tending to one. For any ordinary \(n\)-dimensional lattice \(S\), ball packing bounds its Hermite invariant by
\[
 \frac{\lambda_1(S)^2}{\operatorname{covol}(S)^{2/n}}\le
 \gamma_n\le\frac{4\Delta_n^{2/n}}{\operatorname{vol}(B^n_1)^{2/n}}
 \le\left(\frac{2}{\pi_{\rm circ} e}\,2^{-1.18}+o(1)\right)n.
\]
Here \(\Delta_n\le 2^{-0.59n}\) for sufficiently large \(n\), and the unit-ball volume uses Stirling's formula. Every saturated \(K\)-line in \(T\) has ordinary dimension \(n\) and minimum at least \(\mu(L)\). Thus its squared determinant scale exceeds \(9Q/8\) for sufficiently large \(n\), since \(2^{0.18}>9/8\). The whole lattice has squared scale \(Q[L:T]^{1/n}<9Q/8\). A proper first term would have to be a marked line, which proves the assertion. Across every projective prefix of length \(\ell<n\log_2(9/8)\), the reported slope is exactly \(Q2^{\ell/n}\), independent of the residue. The same proof applies under an invariant change of metric with relative eigenvalues in \([a,b]\) whenever \((b/a)[L:T]^{1/n}<9/8\). [Native high-minimum estimate](NATIVE_GRAPH_HALF_PROJECTIONS.md#the-minimum-of-the-native-graph) · [Packing exponent, equation (1.1)](https://arxiv.org/pdf/1212.5966#page=2)

The same index budget accommodates overgroups and mixed rational neighbors. For a commensurable marked lattice \(T\) in the original rational space let \(E=L\cap T,\ a=[L:E],\ b=[T:E]\). Each saturated line in \(T\) has squared scale at least \(g_L(U)b^{-2/n}\), because \([T_U:E_U]\le b\) and \(E_U\subseteq L_U\). The ambient squared scale is \(Q(a/b)^{1/n}\). Thus the line-to-ambient ratio is greater than \((9/8)(ab)^{-1/n}\). Every such neighbor with \(ab<(9/8)^n\) again has just one filtration block. The indices are computable by ordinary normal forms.

For arbitrary written marked bases, the missing information in these slopes can be made explicit. Perturb the metric by a rational invariant positive form of relative operator norm below \(1/100\), small enough to retain the original first grade as the only source of minimizers. One can isolate a single winning \(K\)-line this way. For a word \(w\), the range of \(\sum_{j=0}^{2n-1}J^jw(J^jw)^{\mathsf T}\) is the real span of \(Kw\), so each pair of capped words on distinct lines gives a proper hyperplane of ties in the space of invariant metrics. Rational perturbations avoid the finite union. Equivalently, for polynomial written heights one can separate these orbit sums with positional weights on their entries and scale by the integral grade gap. All projective children through depth \(\lfloor n/8\rfloor\) still have just the ambient slope.

The native graph is free of rank two. Changing its written \(R\)-basis by an element of \(\mathrm{SL}_2(R)\) can move the residue of that unique winning line at this depth to any projective point. Over \(R/\pi^\ell\), a primitive column has a unit coordinate and is reduced to an axis by elementary row operations and a unit diagonal of determinant one. That diagonal itself is a product of elementary matrices, whose entries lift to \(R\). Thus the action on these local projective points is transitive. The reported slopes of every marked child through the tested depth remain identical under recharting. A selection rule given only these shallow slope values must retain all \(3\cdot2^{\ell-1}\) points at positive depth \(\ell=\lfloor n/8\rfloor\) to guarantee coverage. The observation omits the original Gram entries, longer residue queries, and certificate data beyond the slopes. The one-block assertion before perturbation holds in the native coefficient metric itself.

Even going directly to full precision and sampling a projective point uniformly has a small probability of recovering any winning line by saturation. For a saturated line \(U\), let \(j\) be the largest shared prefix length of its residue and the sampled \(C\), with \(j=0\) if they already differ at the residue field. Two free rank-one summands at depth \(\ell\) with common prefix \(j\) intersect in \(2^j\) elements. In a local basis taking the first line to an axis, the second coordinate of a primitive generator of the other has truncated valuation \(j\). Therefore
\[
 g_{L_C}(U)=g(U)2^{2(\ell-j)/n}.
\]
For the first filtration term to return \(U\), its scale must be at most the ambient \(Q2^{\ell/n}\). This requires \(j\ge(\ell+n\log_2(g(U)/Q))/2\), including cases where only a proper sublattice of \(L_U\) remains in \(L_C\). At depth \(s\ge1\) the probability that a uniform projective point has a specified prefix is \(1/(3\cdot2^{s-1})\). All winning lines together number at most \(3^{2n}\), since distinct shortest words have distinct reductions modulo \(3L\) by the triangle inequality. At the algorithm's precision \(\ell=1+\lceil n\log_2(\mu/Q)\rceil\) on the native high-minimum event, a union bound gives success probability at most \(2^{-\frac12 n\log_2 n+O(n)}\) per uniform trial. The estimate charges accidental recovery after saturating the returned line as well as keeping the winner intact. It concerns uniform residue sampling with the stated filtration readout.
