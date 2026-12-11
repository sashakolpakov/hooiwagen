# Short vectors with an approximate relation at scattered embeddings

Alexander Kolpakov

Suppose a shortest word has several specified polynomial readings. At a positive fraction of the complex embeddings, their values lie within a small distance of one unknown complex hyperplane. Both the hyperplane and those embeddings may depend on the word. The following search recovers an original shortest vector in quasipolynomial time under explicit degree, precision and window bounds. A whole-ball test using the full Gram fails for independent homogeneous linear readings at this precision; rotation averaging explains the failure.

## Physical coordinates and the promise

Let the dyadic source degree be \(n\), its marked module rank be fixed and its written bit length be \(\beta\). At the fixed-rank independent-vector incumbent of squared cost \(B\), take a canonical prefix and integral reading frame. Padding and interleaving its lanes gives an injective rational-linear map \(v\mapsto z(v)\) to \(K'=\mathbb Q(\xi)\), where \(\xi=\zeta_{2N}\), \(N=O_r(n)\) is dyadic, and integral words have integral images. Every word through \(B\) survives and has coefficient square sum \(q_0(z)\le C=\mathrm{poly}_r(n)\). Inversion tests the unused lanes, integrality, lattice membership and original energy. A supplied chart with these properties also suffices. Write \(\sigma(\xi)=\xi^5\), of order \(f=N/2\) for \(N\ge4\). Small bounded degrees admit ordinary exact lattice search. [Physical frame](../../PRIMITIVE_PAIRED_FRAMES.md) · [Packing and inverse](UNKNOWN_FOLDED_WORD_RELATIONS.md#packing-all-the-tracks)

Take \(t\) polynomials \(F_i\in\mathbb Z[\xi][T_0,\ldots,T_{b-1}]\), linearly independent over \(K'\) as formal polynomials. Put \(\alpha_i=F_i(z,\sigma z,\ldots,\sigma^{b-1}z)\). Let \(U\ge1\) bound every \(|\gamma\alpha_i|\) at the cap. For example, every conjugate of \(z\) has absolute value at most \(\sqrt{NC}\). Substituting this into the sum of the absolute coefficient bounds of a feature gives a usable \(U\). Rational coefficients can be cleared together, scaling the absolute error by the same factor. Numerical polynomial degree and term counts are charged.

For a word to qualify there must be a unit vector \(c\in\mathbb C^t\) and a set \(A\) of at least \(\lceil\delta N\rceil\) embeddings such that
\[
           |c^* (\gamma\alpha_i)_{i=1}^t|\le\epsilon
           \qquad (\gamma\in A).
\]
The same \(c\) works throughout \(A\). Its coordinates need no algebraicity or height bound. Define
\[
 M=\lceil 2t/\delta\rceil,\quad w=bM,\quad
 \eta=(\delta/2)^t,\quad R=\sqrt{t}\,U .
\]
Assume \(w\le f\), \(t\epsilon\le R\), and \(R^t(t\epsilon/R)^\eta<1\). The explicit precision \(\epsilon\le (R/t)(2R)^{-t/\eta}\) suffices. For polynomial numerical \(C\), feature degree and term counts, and \(w=O(\log n)\), the search costs \(\exp(O_r(\log^2 n))\mathrm{poly}(\beta)\), counting feature input and precision bits. Bank construction has its own cost. One can try all independent subsets of size at most \(t\) in a polynomial-size bank. A union of quasipolynomially many precomputed dictionaries has the same asymptotic search price.

## From scattered embeddings to an exact equation

Choose a uniform starting embedding \(\gamma\). Among \(\gamma\sigma^{bj}\), \(0\le j<M\), let \(X\) be the number in \(A\). Its mean is at least \(\delta M\). The sequence \(\binom{x}{t}\) on nonnegative integers is convex, with zero value for \(x<t\). Averaging over all \(t\)-subsets of the positions gives
\[
 \frac{\mathbb E\binom Xt}{\binom Mt}
 \ \ge\ \frac{\binom{\lfloor\delta M\rfloor}t}{\binom Mt}
 \ \ge\ (\delta/2)^t .
\]
More generally one may choose \(M\) with \(\lfloor\delta M\rfloor\ge t\) and use \(\eta=\binom{\lfloor\delta M\rfloor}{t}/\binom Mt\) in the precision test. Consequently one subset \(I\) has all its positions in \(A\) for at least \(\eta N\) starting embeddings. This count uses all embeddings, including the two cosets of \(\langle\sigma\rangle\).

Extend \(\sigma\) to the coefficient-and-variable shift \(S\), with \(S T_j=T_{j+1}\). Form
\[
             D_I=\det[(S^{bj}F_i)]_{j\in I,\ 1\le i\le t}.
\]
Each row uses its own block of indeterminates. The vectors of its monomial coefficients span \(K'^t\), by formal independence and the coefficient automorphism. Select one coefficient vector per row, successively outside the span of the earlier choices. The coefficient of the product of the selected monomials is their nonzero determinant. Thus every enumerated \(D_I\) is a nonzero formal polynomial.

At an embedding its evaluated rows have norm at most \(R\), so the absolute determinant is at most \(R^t\). At jointly good positions rotate the columns unitarily so the first column consists of the errors against the common normal (using its conjugate for rows of unbarred values). Expansion down this column gives the upper bound \(t\epsilon R^{t-1}\), since each complementary minor has rows of norm at most \(R\). For the subset obtained above, the absolute field norm of the evaluated integral determinant is therefore at most
\[
                  [R^t(t\epsilon/R)^\eta]^N<1.
\]
It vanishes. This proof permits good embeddings separated by arbitrarily many bad embeddings in the Galois cycle. For example \(z=\sqrt2\), \(F_1=1,F_2=T_0\), has an exact complex relation on the half of the embeddings taking \(z\) to \(+\sqrt2\). The two values \(1,z\) are independent over \(\mathbb Q(i)\). The determinant for shifts \(0,1\) is \(-2\sqrt2\) and the determinant for \(0,2\) vanishes. This is a first word in the coefficient metric of \(\sqrt2\,\mathbb Z[\xi]\): multiplication by \(\sqrt2\) doubles all squared lengths.

## Recovering a physical shortest vector

Enumerate the \(\binom Mt\) subsets. If features have degree at most \(k\ge1\), select \(P\equiv5\bmod 2N\) prime with \(P>\max(4C,tk,5)\). The progression construction has polynomial numerical price in \(N+C+tk\). Factor \(P=\pi\bar\pi\) in the Gaussian integers. The residue field at \(\pi\) in \(K'\) has degree \(f\) over \(\mathbb F_P\) and Frobenius \(\sigma\). Divide all coefficients of \(D_I\) by their common local power of \(\pi\). The reduced polynomial remains nonzero after \(T_j=T^{P^j}\) because each exponent digit is less than \(P\). Its degree is at most \(tkP^{w-1}<P^f\).

Find its residue roots by gcd and finite-field splitting. For any lifted root \(a\), the only possible integral reading of squared length at most \(C\) is \(a-\pi\operatorname{round}(a/\pi)\), with power-basis rounding. Multiplication by \(\pi\) scales lengths by \(\sqrt P\). Check the cap and inverse physical chart, discard zero, and minimize the original grade across all returned words. Every qualifying word is covered. Other returned words can only improve the reported incumbent. If one shortest word qualifies, the answer is exact. If the entire ball qualifies, these checks recover the entire ball. [Finite-field splitting and physical rounding](UNKNOWN_FOLDED_WORD_RELATIONS.md#classical-root-recovery-in-the-packed-chart)

The determinant expansion has at most \(t!\) times the product of the term counts before collection. The number of choices, expanded bit size and numerical root degree all meet the displayed budget. In particular the required number of precision bits is \(O((2/\delta)^t t\log(2tU))\), and constructing or checking such binary thresholds is included. The classical recovery can use deterministic trace splitting. The initial physical frame inherits the success guarantee of the canonical preprocessing. The affine-template case has a separate algorithm using only integer linear sections, which can admit larger windows. [Affine-template solver](ARCHIMEDEAN_LIST_DECODING_OF_INTEGRAL_READINGS.md#an-affine-predictor-space-without-a-parameter-mesh)

An exact check used \(N=8,\ z=\sqrt2=\xi^2-\xi^6,\ C=2,\ M=4,\ t=2,\ \delta=1/2\), with the sharper \(\eta=1/6\). The six determinants for \(1,T_0\) are differences of two conjugates. For \(P=37,\ \pi=6+i\), their residue roots together form \(\mathbb F_{37^2}\) inside \(\mathbb F_{37^4}\), since positive shift differences are \(1,2,3\). These roots are exactly \(a+b\xi^2\bmod\pi\) for \(0\le a,b<37\). All 1,369 residues were rounded using exact rational coefficients and tested against the cap and membership in \(\sqrt2\,\mathbb Z[\xi]\). This recovered eight nonzero vectors at the correct squared minimum two. Direct comparison with the sixteen signed-root multiples of \(\sqrt2\) found precisely those fixed by \(\sigma^2\), including \(\sqrt2\) itself. The check uses all six root sets by their explicit subfield description.

## A whole-ball test using the full Gram

There is an exact restriction on attempts to certify the promise by controlling a mean square at all embeddings. For an integral word let \(A(v)\) be the \(N\)-by-\(t\) integer matrix with coefficient columns \(\alpha_i(v)\). Parseval in the dyadic power basis gives
\[
 S(v)=N^{-1}\sum_\gamma u_\gamma(v)u_\gamma(v)^*
     = A(v)^T A(v),\qquad u_\gamma(v)=(\gamma\alpha_i(v))_i .
\]
This integral Gram has trace at most \(tU^2\). If its columns are rationally independent, its determinant is a positive integer, whence \(\lambda_{\min}(S(v))\ge(tU^2)^{1-t}\). This also applies to polynomial features. Below this mean-square threshold even a word-specific normal forces an exact rational relation at every embedding.

For homogeneous linear features write \(u_\gamma(v)=T_\gamma v\) in real source coordinates with positive Gram \(G\). An input-only coverage test seeks a Hermitian density matrix \(\rho\succeq0\), \(\operatorname{tr}\rho=1\), satisfying
\[
 B\sum_\gamma \operatorname{Re}(T_\gamma^*\rho T_\gamma)
 \preceq (N-\lceil\delta N\rceil+1)\epsilon^2 G.                 \tag{1}
\]
For every real \(v\) in the ellipsoid, minimizing total error over unit normals costs at most the density-weighted error. Fewer than \(\lceil\delta N\rceil\) places with error at most \(\epsilon\) would give a strictly larger total. Thus (1) implies coverage. Conjugation averaging permits real symmetric \(\rho\), and the sums of its coefficients are rational traces. For rational thresholds this is a real feasibility test on \(t(t+1)/2\) parameters. Positive semidefiniteness is equivalent to nonnegativity of all elementary symmetric functions of the eigenvalues of each real symmetric matrix. Singly exponential real feasibility costs \((rn)^{O(t^2)}\mathrm{poly}(\beta)\), including written feature and threshold lengths in the input. Homogeneous independent linear forms have \(t\le b\), so \(bt=O(\log n)\) suffices for the target cost.

In the equivariant chart this test fails on **every marked ball containing a nonzero word** at the decoder's precision, even for features chosen from the full Gram. Write \(F_i=\sum_{j<b}a_{ij}T_j\). Fix an affordable nonzero word \(v\). Its \(2n\) root rotations are affordable and their packed readings are \(\zeta_{2n}^m z(v)\). Suppose \(b\le\operatorname{ord}_{2n}(5)\), as holds for logarithmic windows at sufficiently large \(n\). The rotation characters for \(j<b\) are distinct. Average \(S(J^m v)\) over rotations. Orthogonality removes all cross terms with different \(j\). Normalized trace on each remaining block gives the Gram matrix of the stacked integral coefficient columns for \(a_{ij}\sigma^j z(v)\), stacked over \(j\) and with columns indexed by \(i\). This stack has column rank \(t\): a dependence would give the same dependence among the formally independent coefficient rows, since each \(\sigma^j z(v)\) is nonzero. The integral Gram has determinant at least one and trace at most \(tU^2\). Its least eigenvalue is at least \((tU^2)^{1-t}=R^{2-2t}\).

Applying (1) to each rotation would give \(\operatorname{tr}(\rho\,\operatorname{avg}_m S(J^m v))\le\epsilon^2\). The decoder hypothesis implies \(\epsilon<R^{1-t}/t\), since \(R\ge1\) and \(\eta\le1\). These inequalities contradict one another. This applies to the averaged linear-feature certificate, including an input-dependent choice of its density matrix. The scattered-place solver can choose its good set and normal separately for each word.

## What a dictionary fixed before the fine input can recover

Take the physical graph \(y=Hx\bmod Q\) at \(Q=n^2\), with \(H\) uniform above a fixed prefix modulo four. The canonical packing \(z=x(\xi^2)+\xi y(\xi^2)\) has \(N=2n\) and \(q_0(z)=q_0(x)+q_0(y)\). Minkowski gives a nonzero word through \(C=2nQ\). A bank of the stated quasipolynomial size fixed before the fine digits gives at most \(\exp(O(\log^2 n))\) integral candidate pairs through this cap, by the root count and unique rounding before testing graph membership.

For a fixed nonzero candidate with nonzero incidence, \(x\ne0\) for sufficiently large \(n\). Its greatest common dyadic coefficient divisor \(d\) satisfies \(d\le\sqrt{2nQ}\). Multiplication by \(x/d\) modulo \(Q/d\) above the fixed prefix gives incidence at most \((8d/Q)^n\). A union bound over all candidate pairs proves
\[
 \Pr[\text{some nonzero affordable graph word qualifies}]
 \le \exp(O(\log^2 n))(8\sqrt{2/n})^n
 =n^{-n/2+o(n)} .
\]
The complex parameters may still depend arbitrarily on \(H\) and on the actual shortest word. The fixed objects here are the physical packing and the dictionary bank. The estimate coexists with the high-probability lower bound on the native graph minimum. [Native incidence](NATIVE_GRAPH_POLYNOMIAL_AVOIDANCE.md#a-dimension-and-degree-estimate) · [Native graph minimum](NATIVE_GRAPH_HALF_PROJECTIONS.md#the-minimum-of-the-native-graph)

The quasipolynomial recovery theorem applies when a constructed bank covers a winner. General coverage by a bank derived from the full marked input remains open.
