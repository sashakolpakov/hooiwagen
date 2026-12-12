# Exact dyadic SVP with one quadratic-place check and an LCD Reed–Solomon coefficient code

Let \(n\ge2\) be a power of two, \(R=\mathbb Z[X]/(X^n+1)\), and \(q\) the sum of squares in the coefficient basis over all tracks. A quadratic place here is the kernel \(P\) of evaluation at an element \(\omega\) of order \(2n\) in \(\mathbb F_{p^2}\), with \(p\equiv-1\bmod 2n\). Frobenius sends \(\omega\) to \(\omega^{-1}\). The images of \(1,X\) span the residue field, so \([R:P]=p^2\).

**Theorem.** At each fixed \(R\)-rank \(r\ge1\), exact SVP in an arbitrary positive integral invariant metric on a dyadic module reduces to one exact SVP instance in \(R^{2r}\) with the ordinary coefficient norm. The new lattice is the kernel of one surjective equation
\[
             \sum_{l=1}^{2r} v_l f_l(\omega)=0\quad\text{in }\mathbb F_{p^2}.
\]
Its ordinary index is \(p^2\). Its coefficient code over \(\mathbb F_p\) is a length \(m=2rn\), dimension \(m-2\), distance-three generalized Reed–Solomon code. The code has zero Euclidean hull, and its two-dimensional Euclidean dual is anisotropic. The reduction preserves the conductor \(2n\). It uses unconditional expected polynomial bit time, produces output of polynomial bit length on every run, and recovers an input minimum from every output minimum. One numerical minimum query also suffices for the numerical value.

In particular a bound \(n^{O_r(\log n)}\operatorname{poly}(S)\) on the publicly presented targets transfers with the same type of bound to the original problem. A bound quasipolynomial in the whole bit length transfers as a bound quasipolynomial in the whole bit length. The field size can be very large in numerical value. This comparison concerns arbitrary track weights constructed from the input and both ordinary redundancy coordinates at the same quadratic place.

One family of these equations does admit an unconditional solver. If the parity row has a sufficiently short projective lift over a dyadic subfield of polylogarithmic degree, that lift can be found from the public input in deterministic quasipolynomial time. A quartic family has polynomial running time, nonorthogonal shortest vectors, and squared minimum growing linearly in \(n\). An independent form of the original reduction uses a single split prime ideal with an explicit cost on each ordinary integer coefficient. [Subfield condition, proof and exact checks](ONE_PLACE_SUBFIELD_SVP.md) · [Scalar coefficient cost](NATIVE_PRIME_PERIODIC_COST.md)

## Encode the source and fix the separation bounds

The [coefficient reduction](COEFFICIENT_REDUCTION.md) gives a full \(R\)-submodule \(L\subset R^r\) in the standard metric, including when the input module is nonfree. Its integral basis map preserves minimizers by a known scale and the gap between successive integer squared energies. The [dual-generator construction](DYADIC_GRAPH_LIFT.md) gives a matrix \(U\in\mathrm{Mat}_r(\mathbb Q[X]/(X^n+1))\) such that \(x\in L\) exactly when \(Ux\in R^r\) for \(x\in R^r\). It takes at most \((rn)^{O(r)}\operatorname{poly}(S)\) work for input bit length \(S\). In brief, \(L^*/R^r\) has at most \(r\) generators locally at every prime, since the localizations are discrete valuation rings. Tuples from a lattice basis which generate at the participating primes are glued by integral ideal operations and CRT. The entries of \(U\) are the conjugates of the resulting dual generators, so the coefficients of \(Ux\) test every scalar rotation. Take any positive integer \(d\) clearing the coefficients of \(U\).

Let \(B\ge1\) be a squared length of a nonzero basis vector of \(L\). Set
\[
\begin{split}
 g&=2rn+4,\qquad C=rn+2rg,\qquad
 a=2^{\lceil\log_2(16C(B+2))\rceil},\\
 K&=1+a^2,\qquad \Delta=2aC+C^2,\qquad T=K(B+\tfrac12),\\
 M&=d(1+a+C)\lceil\sqrt T\rceil,\qquad b=2(1+g)M+1 .
\end{split}
\]
We have \(\Delta(B+2)<K/4\), by \(C/a\le 1/(16(B+2))\). Choose \(p\equiv-1\bmod 2n\) with
\[
 p>\max(d,b,g),\qquad p^{2/n}>(1+g)M\sum_{i=0}^{r-1} b^i. \tag{1}
\]
All bounds can be tested with integer powers. For an explicit unconditional sampling rule take \(q_0=2n\), \(Y\) the maximum of \(d,b,g,((1+g)M\sum_{i=0}^{r-1}b^i)^{n/2}\), and
\(\ell=\lceil\log_2(Y+1)\rceil+100(q_0^2+1)\). Sample candidates in \((2^\ell,2^{\ell+1}]\) congruent to \(-1\bmod q_0\) until deterministic primality testing accepts. The explicit prime number theorem in progressions at both endpoints gives \(\theta(2x;q_0,-1)-\theta(x;q_0,-1)\ge x/(2\varphi(q_0))\) there. Indeed the error at each endpoint \(u\) is at most \(u/(160\log u)\) and \(\log x\ge q_0\). The stated \(\ell\) clears the explicit threshold, as in the existing prime-selection calculation, which applies to every reduced residue. The success probability is \(\gg1/\ell\). Since \(p\equiv3\bmod4\), use \(\mathbb F_p[i]\) with \(i^2=-1\). For uniform nonzero \(z\), \(\omega=z^{(p^2-1)/(2n)}\) has exact order \(2n\) with probability \(1/2\), certified by \(\omega^n=-1\). [Bennett–Martin–O’Bryant–Rechnitzer, Theorem 1.2](https://personal.math.ubc.ca/~bennett/BeMaObRe-IJM-2018.pdf#page=5) · [Explicit threshold calculation](ONE_CHECK_NORMAL_FORM_PRIOR_ART.md) · [Agrawal–Kayal–Saxena primality test](https://doi.org/10.4007/annals.2004.160.781)

Start with \(H=aI+\operatorname{round}(pU)\), rounding in the coefficient basis. Permit a correction \(s_j+z_jX\) in the first entry of column \(j\), where \(0\le s_j,z_j<g\). For every such choice let \(E=H-pU-aI\). The Euclidean operator norm satisfies \(\|E\|_{\rm op}\le C\). Multiplication by \(X\) is a signed permutation. Thus each rounded convolution block has norm at most \(n/2\), and each corrected first-row block adds at most \(2g\). Summing block bounds across the \(r\) inputs, or using block row and column sums, gives the displayed \(C\).

Next choose \(0\le\ell_i<g\) with \(\ell_1=0\) and put \(t_i=b^{i-1}(1+\ell_i X)\), so \(t_1=1\). For input tracks \(x=(x_1,\ldots,x_r)\) and output tracks \(e=(e_1,\ldots,e_r)\), the lattice is
\[
 \sum_{i=1}^r t_i(\omega)\big(e_i(\omega)-(Hx)_i(\omega)\big)=0. \tag{2}
\]
Evaluation on \(e_1\) alone is onto. Thus (2) has index \(p^2\) as claimed, and multiplying all tracks by \(X\) preserves it. The next argument works for every allowed correction and every allowed \(\ell_i\).

## A low check value separates all the rational row equations

For \(x\in L\) choose \(e=(H-pU)x=(aI+E)x\). This lies in \(R^r\) and satisfies (2), since \(Ux\) is integral. The energy of the pair obeys
\[
 \left|q(x,e)-Kq(x)\right|\le\Delta q(x). \tag{3}
\]
In particular each \(x\) through \(B\) lifts below \(T\). Conversely suppose an integral pair in (2) has energy at most \(T\), and write \(w=e-(H-pU)x\). The entries \(d w_i\) are in \(R\) and each has coefficient norm at most \(M\), by the bound on \(E\). Multiplication of (2) by \(d\) gives
\[
 F=\sum_{i=1}^r b^{i-1}(1+\ell_iX)d w_i\in P.
\]
Here \(dpUx\) vanishes after reduction at \(P\). The coefficient norm of \(F\) is at most \((1+g)M\sum_{i=0}^{r-1}b^i<p^{2/n}\). For any nonzero \(F\in P\), \(p^2\) divides the absolute field norm since \((F)\subset P\). Parseval and arithmetic–geometric mean on its \(n\) conjugates yield \(\|F\|_2^2=n^{-1}\sum_\sigma|\sigma F|^2\ge |N(F)|^{2/n}\). Thus \(F=0\).

In each coefficient the signed integer digits of this zero base-\(b\) expansion have absolute value at most \((1+g)M<b/2\). Reduction modulo \(b\) and division by \(b\), successively, force every digit to vanish. Since \(1+\ell_iX\ne0\) in the field, \(w_i=0\) for all \(i\). Now \(pUx=Hx-e\in R^r\) and \(dUx\in R^r\). Bézout for \((p,d)=1\) implies \(Ux\in R^r\), hence \(x\in L\) and \(e\) is its unique prescribed lift. In particular a nonzero pair below \(T\) has \(x\ne0\). If \(q(x)\ge B+1\), then (3) gives \(q(x,e)\ge(K-\Delta)(B+1)>T\). This proves equality of the entire target ball through \(T\) with the lifts of the source ball through \(B\).

The minimum \(\nu\) of (2) is below \(T\) by feasibility of \(B\). In this ball (3) puts each energy within \(K/4\) of \(Kq(x)\), so the source grades are strictly ordered. Every target minimizer projects to a source minimizer and \(\mu(L)\) is the nearest integer to \(\nu/K\). The preliminary coefficient reduction has a known positive integer multiplier \(d_0\) with \(|\mu(L)/d_0^2-\mu_{\rm input}|\le\mu_{\rm input}/(4B_0+4)<1/4\), where \(B_0=\min_i G_{ii}\) bounds the original squared minimum. A second nearest-integer operation recovers the original numerical minimum. Different vectors at one source grade can acquire different energies.

## Separate the projective columns and enforce the dual norm

Write \(v_{r+i}=t_i(\omega)\) and \(v_j=-\sum_i t_i(\omega)H_{ij}(\omega)\) for \(1\le j\le r\). The \(m\) coefficient columns of (2) are \(v_l\omega^h\) for \(0\le h<n\). A nonzero \(v\) yields \(n\) different \(\mathbb F_p\)-lines under these rotations. Indeed \(\omega^h\in\mathbb F_p\) iff \(\omega^h=\omega^{-h}\), equivalently \(n\mid h\). Two such projective orbits are either equal or disjoint. Choose tracks so that each new representative avoids the union of all earlier lines.

Choose \(t_i\) in increasing order starting with \(t_1=1\). Each forbidden line excludes at most one value of \(\ell_i\): in the basis \(1,\omega\) the points \(1+\ell\omega\) lie on an affine line missing the origin, and the nonzero scalar \(b^{i-1}\) is in \(\mathbb F_p\). There are at most \((i-1)n<g\) forbidden lines. Each new \(t_i\) is nonzero.

Now fix the input tracks \(j\) in turn. Its first-row correction changes \(v_j\) by \(-s_j-z_j\omega\), independently of every other input track because \(t_1=1\). Any specified \(\mathbb F_p\)-line contains at most \(g\) points of this translated \(g\)-by-\(g\) grid, as \(p>g\). The origin, if present, lies on an earlier line. The last track also has to satisfy
\[
                     S_v:=\sum_{l=1}^{2r}v_l\overline{v_l}\ne0. \tag{4}
\]
Here \(\bar v=v^p\) and all other terms are already fixed. For each fixed \(z_j\), the norm of \(v_j\) is a monic quadratic in \(s_j\), so at most \(2g\) grid points fail (4). Altogether at most \(((2r-1)n+2)g<g^2\) choices are excluded at any stage. Testing the grids determines valid corrections in polynomially many field operations. In particular all \(m\) coefficient columns are nonzero with distinct projective lines.

Let \(\mathcal C\) be the \(\mathbb F_p\)-kernel of these columns. Its parity matrix has rank two; no dependency uses at most two columns, and any three columns have a dependency with all three coefficients nonzero. Thus its minimum Hamming distance is exactly three. For completeness it has an ordinary affine generalized Reed–Solomon presentation in the **given** coordinates. Label the columns \(u_1,\ldots,u_m\). Choose independent linear forms \(\lambda,\tau:\mathbb F_{p^2}\to\mathbb F_p\) with \(\lambda_j=\lambda(u_j)\ne0\) for all \(j\). Among the \(p+1>m\) possible kernels at least one works, and a search through \(m+1\) distinct kernels suffices. Then \(\xi_j=\tau(u_j)/\lambda_j\) are distinct. Put
\[
       \gamma_j=\left(\lambda_j\prod_{i\ne j}(\xi_j-\xi_i)\right)^{-1}.
\]
The two parity rows in this basis are \((\lambda_j)\) and \((\lambda_j\xi_j)\). Lagrange interpolation gives \(\sum_j f(\xi_j)/\prod_{i\ne j}(\xi_j-\xi_i)=0\) for every polynomial of degree at most \(m-2\), by comparing coefficients of degree \(m-1\). Applying this to \(f\) and \(Xf\) for \(\deg f<m-2\) shows \(\mathcal C=\{(\gamma_j f(\xi_j))_j:\deg f<m-2\}\) by dimension.

Finally \(\mathcal C^\perp\) consists of \(D(s)=(\operatorname{Tr}(s v_l\omega^h))_{l,h}\) for \(s\in\mathbb F_{p^2}\), using the finite-field trace. Frobenius inverts \(\omega\), and \(\sum_{h=0}^{n-1}\omega^{2h}=0\) since \(n\ge2\). Expanding the products gives
\[
          D(s)\cdot D(u)=n S_v\operatorname{Tr}(s\bar u).
\]
In particular \(D(s)\cdot D(s)=2nS_v\,s\bar s\ne0\) for \(s\ne0\), since \(p>g\) and (4) holds. The dual is anisotropic and \(\mathcal C\cap\mathcal C^\perp=0\), the LCD condition. This is a property in the actual Euclidean coefficient coordinates.

## Scope and related work

Paz and Schnorr reduce ordinary exact lattice problems to a congruence with cyclic quotient. Here the scalar action is preserved and the additive quotient is \((\mathbb Z/p)^2\), arising as one residue field. Bennett and Peikert use Construction A Reed–Solomon lattices to construct locally dense lattices in their hardness proof for approximate SVP. The reduction above instead relates exact search and value on dyadic modules to these conductor-preserving, redundancy-two LCD instances. Its complexity accounts for \(\log p\); bounds polynomial in the numerical \(p\), small-prime families and one-track prime-ideal algorithms have different parameter ranges. The source is unrestricted **within the dyadic fixed-ring-rank problem**. [Paz–Schnorr, ICALP 1987](https://doi.org/10.1007/3-540-18088-5_33) · [Bennett–Peikert, *Hardness of the (Approximate) Shortest Vector Problem*](https://arxiv.org/abs/2202.07736)

## Exact finite replay

At degree four, enumeration in the source coefficient lattice and in an independently formed integral basis of the target kernel gives the following complete ball comparisons. The prime in each fixture satisfies (1) directly. The small replay finds these primes by a forward search, while the complexity proof above uses random sampling in a certified large interval.

| Source rank | Prime bits | Target code | Source and target ball sizes | Source squared minimum | Target squared minimum | Source / target minimum counts |
|---:|---:|---|---:|---:|---:|---:|
| 1 | 60 | \([8,6,3]\) | 49 | 2 | 33,562,627 | 24 / 8 |
| 2 | 143 | \([16,14,3]\) | 33 | 2 | 536,870,914 | 8 / 8 |
| 1, forced correction | 53 | \([8,6,3]\) | 33 | 1 | 4,194,306 | 8 / 8 |

The equality test compares full sets of vectors under the prescribed lift. In the last fixture the zero correction produces a repeated projective line, and the chosen correction is \(X\). Each fixture also verifies the GRS generator, the dual Gram and the empty nonzero ball below the preceding grade. Run from the repository root with PARI/GP using the command at the head of the replay. [Exact replay](../code/experiments/one_place_lcd_svp.gp) · [Rational Gram ball enumerator](../code/experiments/exact_gram_ball.gp)

## Only the mandatory scalar symmetries survive

For \(n>4r\) the output can also be required to be ordinarily indecomposable and have **full Euclidean lattice automorphism group exactly the \(2n\) powers of its shift**. Thus the complete ordinary group can be supplied to the solver. At fixed \(r\) the remaining degrees have bounded ordinary dimension. Only the finite choices in the construction change.

Use \(g=2rn+2n+8r^2+6\) and recalculate the bounds on perturbations and prime size. Require the \(2r\) nonzero track norms \(N_i=v_i v_i^p\) to have pairwise distinct \((2r)\)th powers. For an output track each earlier norm forbids at most \(4r\) extra choices of \(\ell_i\), since \(N(b^{i-1}(1+\ell_i\omega))^{2r}\) has degree \(4r\) with nonzero leading coefficient. For an input track this same calculation excludes at most \(4rg\) grid points per earlier norm. At the last track also exclude every nonzero \(v\) satisfying \(\bar v/v\in\mu_{2n}\), with bar denoting field Frobenius. Each equation \(\bar v=\eta v\) cuts out at most one base-field line. These cost at most \(2ng\) further grid points. Including the previous projective and LCD exclusions leaves a valid choice by the stated bound on \(g\).

The LCD identity \(\Gamma+p\Gamma^\vee=\mathbb Z^m\) in the native metric forces every ordinary automorphism to be a signed permutation. It preserves \(\Gamma\) precisely if it preserves the code. Since the parity check is onto, it induces an invertible base-field map on the check plane. The signed columns are exactly the distinct elements of \({\cal V}=\bigcup_{i=1}^{2r}v_i\mu_{2n}\). Conversely a linear map preserving this set gives a unique signed permutation and a lattice isometry. Thus the full ordinary group is the linear stabilizer of this set.

Every base-field linear map of \(\mathbb F_{p^2}\) is \(z\mapsto u z+v\bar z\). The parameter space has dimension four over \(\mathbb F_p\), and evaluation at \(1,\omega\) shows injectivity. The base track ensures \(\mu_{2n}\subseteq{\cal V}\). For \(z\in\mu_{2n}\) the norm of its image must be one of the \(2r\) norms. If \(uv\ne0\), each allowable norm \(c\) forces \(Y=z^2\) to satisfy the nonzero quadratic
\[
            u\bar vY^2+(u\bar u+v\bar v-c)Y+\bar u v=0.
\]
There are at most \(4r\) possible values of \(Y\), but \(z^2\) takes \(n>4r\) values. Hence the map is multiplication or multiplication followed by Frobenius. It scales every norm by one common \(c_0\). Multiplying the norms in the permuted set gives \(c_0^{2r}=1\). Their \((2r)\)th powers are pairwise distinct, so every individual norm and every track orbit is fixed. The orbit of \(1\) forces the multiplier into \(\mu_{2n}\), and the last-track restriction rules out Frobenius. Exactly the powers of the negacyclic shift remain.

A proper orthogonal direct summand would give a sign involution other than \(-I\), impossible in this cyclic group. Moreover the cap argument puts all minima in the graph of one rational map \(x\mapsto(H-pU)x\) of dimension \(rn<m\). A rank-one ideal in a degree-\(m\) dyadic field with invariant metric has \(m\) independent rotations of each shortest word. These outputs cannot themselves be Euclidean similarities of such ideals. A reduction to one-track ideals by some other construction remains open.

The two larger group checks exhaust all possible images of an independent pair of signed check columns. In dimension 16 the replay tests 960 images and finds exactly 16 automorphisms. In dimension 64 it tests 16,128 images and finds exactly 32 automorphisms, using a certified 670-bit prime. In the latter case exact enumeration finds zero and 32 shortest vectors in each of the two balls. The squared minimum rises from \(2\) to \(8{,}589{,}934{,}594\), and all 32 source minima occur as projections. [Exact arithmetic replay](../code/experiments/one_place_lcd_svp.gp)

## A minimum-containing sublattice can already be acquired from the input

The reduction can make all minima lie in a saturated sublattice of **half the integer dimension that ordinary LLL finds deterministically from the output Gram alone**. It is still equivalent to arbitrary source SVP. This clarifies the role of acquiring a candidate child. The earlier rank-two graph reduction already explained how the canonical-filtration algorithm can recover a short line. The following version applies at every fixed rank and also to the rigid GRS targets above. [Earlier graph-line observation](DYADIC_GRAPH_LIFT.md#what-the-published-rank-two-algorithm-returns)

Let \(d_0=rn=m/2\). In place of the original cutoff take \(B=2^{m+1}B_{\rm span}\), where \(B_{\rm span}\ge1\) bounds the squared lengths of an entire supplied basis of the coefficient module \(L\). Feasibility is sufficient for the preceding proof. This increases the bit length of \(B\) by only \(O(m)\). The intended lifts of this basis give
\[
      \lambda_{d_0}(\Gamma)^2\le(K+\Delta)B_{\rm span},\qquad
      \lambda_{d_0+1}(\Gamma)^2\ge T=K(B+\tfrac12),
\]
where \(\lambda_i\) denotes length. For the second inequality every word below the cap lies in
\(V=\{(x,(H-pU)x):x\in K_n^r\}\), with \(K_n=\mathbb Q(\zeta_{2n})\). Thus
\(2^{m-1}\lambda_{d_0}(\Gamma)^2<T\).

Run ordinary \(3/4\)-LLL on the written Gram of \(\Gamma\). Its \(i\)th basis vector \(b_i\) satisfies \(\|b_i\|^2\le2^{m-1}\lambda_i^2\). To recall the inequality, size reduction and the Lovász condition give \(\|b_i\|^2\le2^{i-1}\|b_i^*\|^2\), and successive Gram–Schmidt squared lengths drop by at most a factor of two per step. Among \(i\) independent vectors of length at most \(\lambda_i\), one has last nonzero basis coordinate in a position \(j\ge i\). Its component along \(b_j^*\) proves \(\|b_j^*\|\le\lambda_i\). Combining the two bounds proves the claim. Hence the first \(d_0\) returned vectors lie in \(V\) and span it over the rationals. Being a prefix of a lattice basis, they generate \(\Gamma\cap V\) integrally. This is exactly the full graph of \(x\mapsto(H-pU)x\) on \(L\), by the same coprime-denominator argument even outside the short ball. [Lenstra–Lenstra–Lovász](https://doi.org/10.1007/BF01457454)

Optimizing the induced metric on this input-generated child still recovers an arbitrary source minimum. The child has the original ring rank and field degree. This is an explicit reduction showing why discovery of a half-dimensional space alone does not price recursive exact optimization in it.

The last replay constructs a 16-dimensional instance over a 305-bit prime, changes its integral basis by a unimodular matrix, and passes only the resulting Gram matrix to LLL. The source basis cap is \(4\), enlarged to \(524{,}288\). The first eight LLL vectors span the predicted graph. Equality of integer Hermite normal forms verifies that their projections generate the entire source lattice. The projector onto this proper space cannot belong to the rational algebra generated by the ordinary automorphism group. Indeed the latter is \(\mathbb Q[J]\simeq\mathbb Q(\zeta_{2n})\), a field. The computation uses the lengths of lattice vectors to identify the space. [Replay](../code/experiments/one_place_lcd_svp.gp)

Hamming distance three also gives no uniform bound on the support of an integer minimizer. Start directly with a source already in coefficient form. In the dense split-prime interval of the native-ideal construction, almost all primes give a rank-one source for which every minimum uses more than \(n/128\) positions. Use these native coordinates for \(x\) in the reduction. Every target minimizer keeps an original minimizer on its first track and hence has support exceeding \(n/128\) among its \(2n\) positions. The coefficient code still contains weight-three residues. Their integer lifts need not reach the first Euclidean shell. [Dense-support counting proof](CARRY_SEPARATOR_WINDOWS.md)

## A precise remaining decision question

An oracle may take only \(p,\omega,(v_i)\) and a squared threshold \(T'\) in binary, on the rigid class above. It asks if a **nonzero** integer coefficient tuple of squared length at most \(T'\) satisfies the one quadratic-place equation. The reduction supplies every item in polynomial expected classical time and has no dependence on uncomputed group elements. A binary search through squared lengths to a known feasible bound uses \(O(\log T)\) oracle calls for an exact value. Rounding back to the coefficient energy and applying the repository's numerical-value reduction then gives an exact value on arbitrary original metrics. The repository's separate original-input search-to-value reduction uses at most \(\log_2 n\) such value queries on dyadic descendants of bounded ring rank, with polynomial additional arithmetic. Thus a uniform quasipolynomial decision routine in \(n\) with polynomial bit dependence on this single equation suffices for vector recovery on the original class. Degree-bounded base cases can be solved directly. [Search from numerical minima](INVARIANT_SEARCH_TO_VALUE.md) · [Value scaling](COEFFICIENT_REDUCTION.md)

There is a simple obstruction to representing the full residue constraint by small exact tables. Across any cut with at least two positions on each side, either side can realize any syndrome in \(\mathbb F_{p^2}\), since two columns span the plane. The matrix of the indicator of (1), with partial assignments indexing rows and columns, has rank exactly \(p^2\) over every field. Choosing one representative per left and right syndrome exhibits a permutation submatrix of size \(p^2\), and rows of the same syndrome coincide. In particular the width of an exact unconstrained linear tensor factorization across that cut is at least \(p^2\), in every ordering. Restricting instead to the actual energy cap and flattening across \(x\mid e\) yields a different exact identity. The matrix is the indicator of a matching on the source ball because all solutions there are the intended graph and \(aI+E\) is injective (\(a>C\)). Its rank is the number of source words through \(B\), including zero. Both statements concern these particular matrices. A decision algorithm may use symbolic field arithmetic or search only a small part of a ball.
