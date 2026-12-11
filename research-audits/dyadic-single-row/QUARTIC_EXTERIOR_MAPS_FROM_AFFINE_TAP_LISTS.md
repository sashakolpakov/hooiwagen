# Acquiring sparse endomorphisms that satisfy the exterior area test

Alexander Kolpakov

At a standard quartic cut of a unary dyadic ideal, the input alone gives a polynomial-size bank containing, up to integer scalar shifts, **every** integral lower-field-linear map satisfying the strict exterior area test. The bank is constructed in bounded-error quantum \(2^{O(\log^2(2n))}\operatorname{poly}(\beta)\) bit time for arbitrary fractional ideals and arbitrary positive invariant metrics. The result does not require an invariant polarized ideal or a supplied rank-one perturbation. The same bound holds for any three nonidentity Galois positions in the full field, provided none is complex conjugation; the positions need not be supplied. [Exterior area and original eigensections](EXTERIOR_AREA_AND_INTEGRAL_EIGENSECTIONS.md) · [Integral tap separation and its exact projections](SPARSE_GALOIS_ENDOMORPHISMS_AND_RANK_ONE_READOUT.md#separating-the-taps) · [Quadratic trace-map acquisition](RECOVERING_TRACE_MAPS_FROM_THE_IDENTITY_COEFFICIENT.md)

## Isolating the off-diagonal energy

Write \(K=\mathbb Q(\zeta_{2n})\), \(O=O_K\), \(I\) for the source fractional ideal, \(q(x)=\operatorname{av}_K(\alpha x\bar x)\) for its physical metric, \(Jx=\zeta x\), and \(c\) for complex conjugation. The input chart, \(I,\alpha\) are obtainable by the usual cyclic-basis and trace linear algebra. For a specified set \(S\) of nonidentity automorphisms allow arbitrary coefficients in
\[
     T(x)=a_1x+\sum_{\sigma\in S}a_\sigma\,\sigma x,\qquad T(I)\subseteq I.
\]
Zeros are allowed. Put \(J_\sigma=I/(\sigma I)\) and \(q_\sigma(b)=\operatorname{av}_K((\alpha/\sigma\alpha)b\bar b)\). The squared determinant scale of \(J_\sigma\) in \(q_\sigma\) is one, without requiring \(\alpha I\bar I\) to be invariant under \(\sigma\). At Fourier embeddings, the tap matrices occupy disjoint permutations of individual entries, so \(\|T\|_{\rm HS}^2/n=\sum_{\sigma\in S\cup\{1\}}q_\sigma(a_\sigma)\).

Assume \(\operatorname{av}_j\|J^jv\wedge TJ^jv\|^2<3q(v)^2/4\) for every real \(v\ne0\); the average is over \(0\le j<n\). For \(n\ge4\) this implies
\[
   \sum_{\sigma\in S}\omega_\sigma q_\sigma(a_\sigma)<3/4,\qquad
               \omega_\sigma=1\ (\sigma\ne c),\quad\omega_c=1/2.       \tag{1}
\]
Take \(v\) of unit length supported on one real character plane (a conjugate pair of embeddings). Every \(\sigma\ne1,c\) sends that plane to a different plane from the source. Two terms can reach the *same* output plane, but then their source phases are conjugates. The cross term has frequency twice the source angle and vanishes in the rotation average. On the source plane the real-linear map is \(z\mapsto A z+B\bar z\). Its squared area on a unit vector of phase \(\phi\) is \(\bigl(\operatorname{Im}(A+B e^{-2i\phi})\bigr)^2\); its rotated mean is \((\operatorname{Im}A)^2+|B|^2/2\). The order-\(2n\) primitive source phases kill both nonconstant harmonics. Discard the diagonal term, apply the physical embedding-weight ratios to the off-plane outputs, and average over all source planes. This gives (1). The smaller degrees can be solved directly.

## Pricing the affine tap lists

Subtract the nearest integer \(l\) to \(\operatorname{tr}(T)/n\) from the identity coefficient. The area is unchanged. The Haar calculation in the exterior note gives \(\|T-lI\|_{\rm HS}^2/n<1+3/(2n)\). For at most four total positions (including the identity), multiplicative Vandermonde interpolation shows \(4(a_1-l)\in O\): all odd places in the identity denominator are units, and its dyadic order is at most \(n+n/2+n/2=2n\). Thus \(z=4(a_1-l)\) has ordinary coefficient squared norm \(q_0(z)<16(1+3/(2n))\). Enumerate all signed coefficient multisets through that numerical bound, including zero. This takes polynomial time. For each \(z\), fix the centered identity coefficient \(z/4\) and work with the centered integral map below.

After some taps have been fixed, let \(U\subset S\) be the remaining positions. Compute one completion satisfying the exact integrality condition, or reject. This is integer linear algebra. For example, parameterize the unknowns in the Vandermonde outer ideals from the original allowed support, and impose membership in \(I\) on every image of an integral basis of \(I\). A successful HNF solution supplies a center \(a_\sigma^0\) at each remaining position. The difference of two solutions is integral and supported on \(U\). Separating its coefficients gives
\[
  a_\sigma\in a_\sigma^0+D_{\sigma,U}^{-1}J_\sigma,\qquad
  D_{\sigma,U}=\prod_{\tau\in U\setminus\{\sigma\}}(\sigma\zeta-\tau\zeta),
  \qquad
  g_{\sigma,U}=2^{-2v_\pi(D_{\sigma,U})/n}.                           \tag{2}
\]
Here \(v_\pi(1-\zeta)=1\) and \(g_{\sigma,U}\) is the squared determinant scale of the outer ideal in the actual \(q_\sigma\) metric. One only needs the containment in (2). Conditioning on each returned tap and rerunning integer feasibility ensures that no independently chosen coordinates are silently joined.

Use the finite hereditary criterion
\[
               \sum_{\sigma\in U}\omega_\sigma g_{\sigma,U}\ge1/2
                      \qquad(\varnothing\ne U\subseteq S).             \tag{3}
\]
For a true completion of a reached node, (1) and (3) imply \(q_\sigma(a_\sigma)<(3/2)g_{\sigma,U}\) for at least one remaining position. Try **every** position and enumerate its entire affine list in (2) through the closed cap \((3/2)g_{\sigma,U}\). This uses the complete arbitrary-target unary affine-ball theorem. Any outer-ideal candidate that fails the next joint HNF check is discarded. The true map survives some order of the choices. At the leaves verify the original integral action and remove duplicates by centered matrix. The resulting list can contain maps that fail the area test. It decides existence of a qualifying map for the polynomial-bit symmetric-tensor sufficient test by screening all candidates, dropping scalars. Under a pure-quartic existence promise the union of the nontrivial candidate eigensections already covers every winning orbit. A tested fixed exterior-projector gap can instead give a cover by original lower-field lines using the walk selector. Both the line solvers and any later recursion are separately priced. [Complete affine list through \(3/2\)](MULTIPRIME_AFFINE_BALLS_AND_FROBENIUS_READOUT.md) · [Expander walk selector](EXTERIOR_AREA_AND_INTEGRAL_EIGENSECTIONS.md#a-polynomial-number-of-walks-at-fixed-margin-and-gap)

## Deciding the full real area test at fixed standard relative degree

There is a deterministic polynomial-bit decision for the **actual quartic inequality** at every fixed standard relative degree \(h=[K:E]\) with \(i\in E\), once the candidate map is given. The same decision applies to a prescribed rational margin. Thus the quartic input-only bank below gives a decision and covering sections on success, without requiring that its map pass a symmetric-tensor relaxation.

Work on the real unit sphere \(q(v)=1\) and put \(T_j=J^{-j}TJ^j\). Since \(\zeta^h\in E\) and \(T\) is \(E\)-linear, \(T_j\) is periodic modulo \(h\). Decompose the real space into the orthogonal complex blocks indexed by one from each conjugate pair of embeddings of \(E\). Every block has complex dimension \(h\), and the \(T_j\) preserve it. For each occupied block, denote its vector by \(u\), its physical squared norm by \(q(u)>0\), and record the \(h+1\) real numbers
\[
 r_j(u)=\frac{\operatorname{Re}\langle u,T_j u\rangle}{q(u)}
     \quad(0\le j<h),\qquad
 s(u)=\frac{\sum_{j<h}q(T_ju)}{h q(u)} .
\]
Let \((R_0,\ldots,R_{h-1},S_0)\) be their convex combination with the block masses \(q(u)\). Orthogonality and the unit-norm condition give the full area as \(S_0-h^{-1}\sum_j R_j^2\). Carathéodory's theorem applied to the particular points of this vector preserves all these coordinates by using at most \(h+2\) of its *distinct* blocks. Rescale each retained block vector to its new mass. Conversely those vectors together are a genuine real input. Thus every counterexample to a strict or weak bound, including an equality in the strict test, has such a representative. No convexification of the range within a single block is needed.

Try every support on at most \(h+2\) blocks. On each use at most \(2h(h+2)\) real vector variables. Directly impose \(q(v)=1\) and compare the resulting quartic area with the threshold, with the strictness appropriate to the failed inequality. There are \(n^{O(h)}\) choices. All block coefficients are real or imaginary parts of elements of the one cyclotomic field \(K\); the real numbers needed are in \(K^+\) since \(i\in K\). One extra real variable for a primitive generator of \(K^+\), its minimal polynomial and a rational isolating interval turn each test into rational real algebraic feasibility. Coefficients have polynomial written height, and degrees in the extra variable are polynomial in \(n\). Fixed-dimensional real algebraic decision therefore costs polynomial bit time at fixed \(h\), including an empty search or a zero margin. Use the global eigenvalue and rotation proof in the exterior note to obtain the original line or eigensection cover after a successful test. [Real algebraic decision algorithms](https://doi.org/10.1007/3-540-33099-2)

For an arbitrary, possibly nonstandard, subfield of fixed relative degree \(h\), a deterministic polynomial-bit test still certifies every fixed **positive margin**, with a controlled loss. Use the full \(n\) correlation coordinates in their normalized RMS norm. A real place of \(E\) contributes an orthogonal block of real dimension \(h\); a complex conjugate pair contributes one of real dimension \(2h\). With the same normalized block quantities we have \(A_T(v)=\sum_b p_b s_b-\|\sum_b p_b r_b\|^2\) and \(\|r_b\|^2\le s_b\) by Cauchy–Schwarz. Draw \(M\ge2\) of the occupied blocks independently with probabilities \(p_b\). Keep their directions and give them their empirical masses, merging repeated draws of the same block. The result is an actual real unit vector \(v'\) on at most \(M\) blocks. The sample second-moment identity gives
\[
  \mathbb E A_T(v')=A_T(v)-\operatorname{Var}(r_b)/M
                        \ \ge\ (1-1/M)A_T(v).
\]
Thus, if \(A_M\) denotes the maximum on at most \(M\) blocks, the global maximum lies between \(A_M\) and \(M A_M/(M-1)\). This argument is used only to prove the deterministic comparison. Enumerate at most \(n^M\) supports and price the \(n\)-term quartic exactly as above in at most \(2hM\) physical variables. To certify global maximum at most \(3/4-\epsilon/2\), require \(A_M\le(1-1/M)(3/4-\epsilon/2)\). For \(M\ge 3/(2\epsilon)\) every map whose true maximum is at most \(3/4-\epsilon\) passes. The cost is polynomial at fixed \(h,\epsilon\), without bounding the spectral height beyond its written bits. This does not decide arbitrary zero-margin instances on nonstandard cuts.

## Three positions and a standard quartic cut

For \(S\) with at most three nonidentity positions and \(c\notin S\), (3) always holds. A singleton has \(g=1\). For two positions each valuation is at most \(n\), and hence each \(g\ge1/4\). For three, an opposite pair of nodes means \(\sigma\zeta=-\tau\zeta\). Without such a pair every difference has dyadic order at most \(n/2\); each \(g\ge1/4\). With an opposite pair, the third node has the same order \(v\le n/2\) relative to both, by ultrametricity. The sum in (3) is
\[
                  2\,2^{-2(1+v/n)}+2^{-4v/n}\ \ge\ 1/2 .
\]
The extremal standard quartic instance gives \(1/8,1/4,1/8\) at the three remaining taps. Guessing up to three unspecified positions incurs \(O(n^3)\) trials. At a standard quartic cut \(K/E\) with \(i\in E\) the three positions are already known, and complex conjugation is absent. Every \(E\)-linear map has the indicated Galois expansion by the trace pairing or independence of automorphisms. For supports containing complex conjugation, (3) is still an exact sufficient test using its half weight.

Each affine list has polynomial cardinality independent of the center and its binary height: subtract any member to obtain a homogeneous list through normalized squared radius six in a rescaled weakly stable unary lattice. Apply the stable-lattice count of Letwin, Reis and Rothvoss, Lemma 4.3. The number of tap trees, centering trials and positions per node is polynomial and each tree has depth at most three. Thus the entire candidate bank has polynomial size. HNF over at most three field unknowns, numerator and denominator ideals, coordinates of candidates and transported matrices all have polynomial bit height also for false branches. For the affine calls use bounded-error amplification over the stated trial count and check exact representatives and energies. The resulting bound is strict quantum quasipolynomial time in \(n\) times polynomial input-bit work. [Weak stability and affine list cardinality](AFFINE_SEMILINEAR_MAPS_IN_DENSE_TOWERS.md)

If qualified maps or their line covers are recursively sought on standard quartic children, a polynomial number of written trial lines at each of \(O(\log n)\) levels gives at most \(2^{O(\log^2 n)}\) nodes. Using original-coordinate cap and basis refresh as in the exterior note gives the same total asymptotic price when the hypotheses and terminal solvers provide full coverage. The polynomial-size union alone does not decide that an unrestricted input has a winning small section. Indeed the sparse-Galois class obstruction excludes all these bounded-energy nonscalar supports simultaneously on most high-minimum canonical unitary classes. [Sparse-support class bound](SPARSE_GALOIS_ENDOMORPHISMS_AND_RANK_ONE_READOUT.md#the-growing-support-obstruction-on-canonical-unitary-classes)
