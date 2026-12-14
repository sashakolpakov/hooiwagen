# Exact module SVP at the same rank with one Euclidean split-prime check

Alexander Kolpakov

Let \(n\ge2\) be dyadic, \(K=\mathbf Q(\zeta_{2n})\), \(R=O_K\), and fix the module rank \(r\ge1\). From a positive rational Gram matrix on a lattice of ordinary rank \(nr\) and an integral isometry acting as multiplication by \(\zeta_{2n}\), one can produce a rational prime \(p\equiv1\pmod{2n}\), a primitive \(2n\)-th root \(a\bmod p\), and coefficients \(c_1,\ldots,c_r\in\mathbf F_p^\times\), with \(c_r=1\). An exact shortest word of
\[
 \left\{z\in R^r:\ \sum_{i=1}^r c_i z_i(a)=0\pmod p\right\},
 \qquad q_0(z)=\sum_{i=1}^r\sum_{h=0}^{n-1} z_{ih}^2,
 \tag{1}
\]
decodes to an exact shortest word for the input. The reduction takes expected classical polynomial bit time at fixed \(r\). The prime and both coordinate maps have polynomial written height. The module map is a bijection onto (1). Its metric distortion is chosen using the gap between input grades, so different tied source words can acquire different output grades. Conversely (1) has an ordinary lattice basis and its signed cyclic mark computable by integer normal form. This gives an exact search equivalence under the stated reduction and leaves optimization at binary prime height as the remaining algorithmic problem.

The [Steinitz conversion](ONE_SPLIT_PRIME_CHECK_AT_FIXED_MARKED_RANK.md) supplies a dense transported Gram at the same rank. The [narrow prime sampler](NARROW_ARCHIMEDEAN_SPLIT_PRIME_SAMPLING.md) selects the determinant in its required ideal class and archimedean shape. Earlier single-syndrome constructions give the Euclidean coefficient metric on twice the source rank. Here a prescribed-determinant matrix realizes the Euclidean check without adding tracks. The ordinary approximation of SVP by a one-congruence problem has a precedent in Paz and Schnorr. [Earlier Euclidean split-prime reduction](../../SINGLE_SPLIT_SYNDROME_REDUCTION.md) · [Paz and Schnorr, ICALP 1987](https://doi.org/10.1007/3-540-18088-5_33)

## The source metric and the determinant

Clear a common denominator of the source Gram. All grades are now integers. Compute an integer upper bound \(B\ge1\) by pricing any supplied nonzero basis vector, and set \(\varepsilon=1/(16(B+1))\). Use the Steinitz chart with the nonfree column first,
\[
                    L=J\oplus R^{r-1},\qquad
 q(y)=\frac1n\sum_{\sigma:K\hookrightarrow\mathbf C} y_\sigma^* H_\sigma y_\sigma .
\]
Here \(J\) may be taken integral, the Hermitian matrix \(H\) is over \(K\), and every \(H_\sigma\) is positive definite. To recover its entries one solves the nonsingular trace-pairing systems for pairs of field-basis vectors. Mark invariance gives sesquilinearity and the original real bilinear form is their normalized trace. The chart, its inverse, \(J\), and \(H\) have polynomial bit length.

Write \(H_\sigma=C_\sigma^*C_\sigma\), with \(C_\sigma\) **lower triangular** and strictly positive real diagonal. Using the reversed coordinate order in ordinary Cholesky gives this orientation. Conjugate places receive conjugate matrices. Set \(\alpha=\det H\), which is totally positive in the real subfield. The narrow sampler on \(J,\alpha\) gives \(x\in J^{-1}\) with
\[
        (x)J=P=(p,\zeta_{2n}-a),\qquad
        \frac{\max_\sigma |\sigma x|^2/\sigma\alpha}
             {\min_\sigma |\sigma x|^2/\sigma\alpha}\le 1+\delta.
\]
We can prescribe an additional lower bound for \(\log p\) of polynomial size by enlarging the norm annulus in that sampler. Put
\[
        Y=\left(\frac{|N x|}{\sqrt{N\alpha}}\right)^{1/(nr)} .
\]
Then \(|\sigma x|/\det C_\sigma\) differs multiplicatively from \(Y^r\) by at most \((1+\delta)^{1/2}\). For \(r=1\) take the map \(y\mapsto xy\) directly, with \(\delta\le\varepsilon\). For the remaining construction suppose \(r\ge2\).

## A triangular target with separated diagonal ratios

Choose totally real \(t_i\in K^+\) approximating the vectors \(((C_\sigma)_{ii})_\sigma\) with relative error at most \(\theta\) at every place. They may be chosen strictly positive. Interpolate the conjugation-compatible data in the power basis, round the rational coefficients with a common denominator, and apply \((1+\mathrm{conj})/2\). All precisions and height bounds are specified below. Put \(\eta=1/4\), choose distinct integers \(\gamma_i=i\), and set
\[
 f_i=1+\gamma_iY^{-\eta},\qquad
 \lambda_\sigma^r=\frac{\sigma x}{\prod_i (\sigma t_i)f_i},\qquad
 D_{i,\sigma}=\lambda_\sigma (\sigma t_i)f_i .
\]
Use matching conjugate choices of the complex \(r\)-th roots. At each place construct a lower triangular target with diagonal \(D_{i,\sigma}\) and strictly lower entries \(\lambda_\sigma (C_\sigma)_{ij}\). Its determinant is exactly \(\sigma x\). The ratio \(|\lambda_\sigma|/Y\) is \(1+O_r(\delta+\theta+Y^{-\eta})\). Up to the unit complex scalar \(\lambda_\sigma/|\lambda_\sigma|\), the target divided by \(Y\) approximates \(C_\sigma\) entrywise to relative operator accuracy specified below.

Round entries on and below the diagonal to elements of \(J^{-1}\) in column one and to \(R\) in the other columns. Above the diagonal set the first superdiagonal to one and all higher entries to zero. Rounding any conjugation-compatible archimedean vector to a written fractional ideal has house error at most a computable bound from a power-basis embedding of an ordinary ideal basis, by rounding its real coefficient vector. Finite-precision rounding with one unit of slack in that basis suffices, including ties. Denote the resulting lower Hessenberg matrix by \(A\). Its determinant is in \(J^{-1}\). Its error \(x-\det A\) has house \(O_*(Y^{r-1})\): every change from the exact triangular target has bounded house and the determinant is multilinear. Throughout, \(O_*\) permits a computable factor with polynomial **logarithm** from the original rounded chart. These factors are independent of the eventual size of \(Y\). All placewise upper bounds are uniform in \(\sigma\).

## Repairing the determinant

The entry in row \(i+j-1\), column \(i\), corresponds to the interval \([i,i+j-1]\). Its determinant derivative is exactly
\[
 d_{i,j}=(-1)^{j-1}
       \det A_{[1,i-1]}\det A_{[i+j,r]},                         \tag{2}
\]
where the subscript denotes a principal submatrix and the empty determinant is one. Expanding the cofactor forces the intervening superdiagonal entries. In either remaining principal determinant the diagonal product is the leading term. Every other nonzero permutation contains at least one superdiagonal factor one and has one fewer factor of size \(O_*(Y)\). Thus \(d_{i,j}\) is the signed product of the **current** diagonals outside its interval plus \(O_*(Y^{r-j-1})\) for \(j<r\). The final derivative at \((r,1)\) is exactly \((-1)^{r-1}\).

Choose a positive integer \(m\) clearing the denominators of the \(t_i\), so \(m t_i\in R\). Since \(J\) is integral, \(R\subseteq J^{-1}\). For \(1\le j<r\), vary the first two length-\(j\) entries by \(+m t_1 z\) and \(-m t_{j+1} z\), respectively, with \(z\in R\). Both updates are legal. The linear derivative is \(D_j=m(t_1d_{1,j}-t_{j+1}d_{2,j})\). In each embedding its leading term, up to the sign in (2), is
\[
 m\!\prod_{l=j+2}^{r} D_{l,\sigma}\;
 \lambda_\sigma(\sigma t_1)(\sigma t_{j+1})
             (\gamma_{j+1}-\gamma_1)Y^{-\eta}.                  \tag{3}
\]
The error from replacing the current by target diagonals is \(O_*(Y^{r-j-1+\eta})\) as long as diagonal changes are \(O_*(Y^\eta)\). The other cofactor error is \(O_*(Y^{r-j-1})\). Since \(2\eta<1\), (3) gives upper and lower bounds for \(|\sigma D_j|\) of order \(Y^{r-j-\eta}\), up to computable factors. The individual derivative \(|\sigma d_{1,j}|\) has order \(Y^{r-j}\). All the divisions below are by nonzero field elements.

At \(j=1\) put \(e=x-\det A\). Round \(e/D_1\) to \(z\in R\) and make the paired changes. Its house is \(O_*(Y^\eta)\). The linear remainder has house \(O_*(Y^{r-1-\eta})\). The mixed quadratic term is \(O_*(Y^{r-2+2\eta})\) by multilinearity, within the same bound because \(3\eta\le1\). This is the only stage which changes diagonal entries after their initial rounding.

For each \(j=2,\ldots,r-1\), induction gives residual of house \(O_*(Y^{r-j+1-\eta})\). First change only entry \((j,1)\) by the rounding of \(e/d_{1,j}\) to \(R\). This correction has house \(O_*(Y^{1-\eta})\) and leaves residual \(O_*(Y^{r-j})\). Recompute the residual and apply the paired correction with \(z\) rounded from \(e/D_j\). Its house is \(O_*(Y^\eta)\). The two intervals overlap. By (2) neither derivative depends on the other updated entry, so the mixed term vanishes exactly. The residual after the pair is \(O_*(Y^{r-j-\eta})\). Earlier off-diagonal corrections are \(O_*(Y^{1-\eta})\) and keep all entries \(O_*(Y)\), as needed for (2) and (3).

After \(j=r-1\), add \((-1)^{r-1}(x-\det A)\in J^{-1}\) to \(A_{r1}\). This last correction has house \(O_*(Y^{1-\eta})\) and makes \(\det A=x\) exactly. At \(r=2\) it follows directly after the diagonal step. Overall the matrix differs from the exact triangular target by \(O_*(Y^{1-\eta})\) at every place.

## Binary height and the source grade gap

Bound \(\|C_\sigma\|,\|C_\sigma^{-1}\|\), every diagonal and reciprocal diagonal by an integer \(K_0\ge2\). The written entries of \(H,H^{-1}\) give such a bound since the extreme singular values of \(C_\sigma\) are square roots of the extreme eigenvalues of \(H_\sigma\). The diagonal of the triangular inverse gives the reciprocal bound. Thus \(\log K_0\) is polynomial in the input size. Choose \(\theta,\delta\le\varepsilon/(10^4r^3 K_0^2)\). For \(Y^{-\eta}\) this small as well, the normalized triangular target, after removing its local scalar phase and composing on the right with \(C_\sigma^{-1}\), differs from the identity by at most \(\varepsilon/8\) in operator norm. Indeed its diagonal before normalization has relative change at most \(\theta+rY^{-\eta}+\theta rY^{-\eta}\), and the defining product for \(\lambda_\sigma\) controls the common scalar. Power-basis evaluation and its inverse are scaled Fourier transforms. Computing the \(t_i\) to the required relative precision uses polynomially many bits.

All constants used to choose \(Y\) can be bounded before sampling. Begin with an integer \(H_0\ge2\) bounding \(n,r,K_0,m,1/\theta,1/\delta\), the house rounding errors for \(J^{-1}\) and \(R\), and \(NJ,(NJ)^{-1},(N\alpha)^{1/2},(N\alpha)^{-1/2}\). Taking \(\theta,\delta\) of the indicated order makes \(\log H_0\) polynomial in the input by ordinary ideal and field arithmetic. Bound each principal determinant error by the sum of at most \(r!\) products of at most \(r\) previous bounds. Bound the leading coefficient in (3) from below by the explicit bounds on \(|\lambda_\sigma|/Y\) and \(\sigma t_i\), using \(|\gamma_{j+1}-\gamma_1|\ge1\). Divide by half the resulting lower coefficient once the smaller powers of \(Y\) are absorbed. Rounding adds a fixed basis error. These rules propagate upper bounds and inverse lower bounds by a number of arithmetic steps bounded in terms of \(r\) alone, giving computable \(H_0^{O_r(1)}\) bounds. Choose \(Y\) large enough that each leading term dominates twice its error and the final relative matrix perturbation times \(K_0\) is at most \(\varepsilon/8\). The positive powers separating those terms include \(Y^{1-2\eta}\) and \(Y^\eta\). A polynomial lower bound on \(\log Y\) in the written input suffices. Since \(p=NJ\sqrt{N\alpha}\,Y^{nr}\), enlarge the sampler's lower norm cutoff accordingly, also allowing for the suffix norms below.

Certified approximations for the initial triangular matrix and local \(r\)-th roots need polynomially many bits because \(\log p\) and the logarithms of the Gram and basis condition bounds are polynomial in the input. Round to within twice the stated basis error. All subsequent determinants, derivatives, field divisions and the final correction are exact. Rounded entries and corrections have polynomial bit size in their specified ideal bases by the house and basis bounds. There are \(O(r)\) stages.

The normalized final matrix times \(C_\sigma^{-1}\) differs from a scalar unitary matrix by at most \(\varepsilon/4\) in operator norm. Squaring the singular-value bounds and averaging gives
\[
 (1-\varepsilon)Y^2q(y)\le q_0(Ay)\le(1+\varepsilon)Y^2q(y)
                      \qquad(y\in K^r).                           \tag{4}
\]
One may also verify a rational Gram sandwich using an approximation to \(Y^2\) within the unused margin. If the first source grade is \(\mu\le B\), then \((1+\varepsilon)\mu<(1-\varepsilon)(\mu+1)\). Hence every shortest output pulls back under \(A^{-1}\) and the Steinitz chart to a source minimum. There is also an exact full-shell cutoff. Put \(D_\varepsilon=(1+\varepsilon)/(1-\varepsilon)\) and let \(\mu_0\) be the canonical output minimum. Since \(D_\varepsilon^2 B<B+1\), (4) gives
\[
       A\,\operatorname{Min}_q(L)=
       \{z\in AL\setminus\{0\}:q_0(z)\le D_\varepsilon\mu_0\}.
\]
Using this equality requires a through-cap listing and its output cost.

## The single check and its coefficients

Define the field elements
\[
 s_i=(-1)^{r-i}\det A_{[i+1,r]},\qquad s_r=1 .
\]
All belong to \(R\) since the suffixes use only free columns. The adjugate identity gives
\[
                 (s_1,\ldots,s_r)A=((-1)^{r-1}x,0,\ldots,0).
\]
Consequently \(AL\) lies in the kernel of (1), with \(c_i=s_i(a)\). The congruence is onto since \(s_r=1\). The ordinary coefficient covolume of \(AL\) is \(|N(\det A)|\,NJ=p\), so equality follows. This argument uses exact multiplication by \(xJ\) even when a chart entry is fractional.

Each proper nonempty suffix determinant is nonzero because its current diagonal product has order \(Y^{r-i}\) at every place and each other term is \(O_*(Y^{r-i-1})\). Each has \(|Ns_i|\le(H_0^{O_r(1)}Y^{r-i})^n<p\) after enlarging the same polynomial-bit lower cutoff. Thus none can lie in \(P\). Evaluation, the integer basis of the target kernel, and both coordinate maps are computable in polynomial bit time. The output objective in (1) uses only ordinary coefficient squares.

## Recovering a word from one physical coefficient

The reduction can encode the entire source word through its incumbent in **any one unsigned coefficient** of its image, up to a common signed rotation. The decoder needs neither the track nor the coefficient position. More generally, prescribe a binary integer \(W\ge1\) before sampling. One known integral measurement \(h\cdot Ay\), \(0<\|h\|_1\le W\), recovers \(y\) up to sign from its magnitude. If \(h\) is unknown it still recovers \(Ky\) for nonzero \(y\).

To see this, take an integral triangular approximation \(F\) to a common multiple of the Cholesky factor, accurate enough for the original grade gap. Write \(f=Fy\) and bound \(\|f\|\le C\) through the incumbent. Give each ordered track pair \(a,b\) its own position \(t_{ab}\in\{0,\ldots,r^2-1\}\). With \(u=r^2+1\), set
\[
 E_{ab}=H^{t_{ab}}+\mathbf1_{a=b}H^u,\qquad
 s=M^n+\sum_{j=1}^{n-1}M^j\zeta^j .
\]
Choose \(H>100(1+WC+r/\varepsilon)\), then \(M>100(1+W\|E\|C+1/\varepsilon)\), taking \(\varepsilon=1/[1000(B+1)]\). Both \(E/H^u\) and \(s/M^n\) are within \(\varepsilon\) of the identity. Write \(E=UT\) by reverse-column Hermite elimination, with \(U\) integral unimodular and \(T\) lower triangular. Prescribe the complex determinant direction of \(sTF\) to the narrow sampler, apply the triangular repair and restore \(U\). Its relative error tends to zero as a fixed inverse power of the scale, with constants of polynomial binary height as above. Retain the global grade-gap accuracy above and increase the precision and lower prime cutoff so the returned scale \(Y\) gives \(\|(A/Y-sEF)y\|<1/(100W)\) on the cap. The common scale and grade-gap comparison still transfer every target first. Taking the target minimum above one keeps every check coefficient nonzero. Setup has expected polynomial bit cost including \(\log(1+W)\). [Prescribed complex direction](NARROW_ARCHIMEDEAN_SPLIT_PRIME_SAMPLING.md) · [Two radix readings](ONE_SHORT_RADIX_READING_IN_A_SAME_RANK_COMPACT_FRAME.md)

Put \(d_a=\sum_j h_{aj}\zeta^{-j}\). Even with additive error \(Y/4\), rounding the normalized measurement gives the constant coefficient of \(s\sum_a d_a(Ef)_a\) up to sign. Balanced \(M\)-digits recover that whole field element before multiplication by \(s\). Its low \(H\)-digits recover every \(d_af_b\), with signs consistent across tracks. Divide a nonzero row by its known \(d_a\), or invert \(F\) on that row to obtain the original field line. For a single coefficient its nonzero row is a signed rotation of \(f\), and the reserved positions identify the track. Check membership and grade after inversion. On a target first, an unknown general measurement costs an additional exact unary SVP on the saturated line. A supplied coefficient thus permits direct readout even from a signed permutation of a target first. Finding a first-bearing value still has its own search cost. [Ordered rotation readings](SEPARATING_ORDERED_ROTATION_READINGS_AND_DECODING_THEIR_SMALLEST_GAPS.md)

A direct scalar search can use the integral source chart alone. For a subfield of degree \(e\ge2\) with root \(\eta\), pack the coefficients of \(Fy\) in a positional row \(\ell(y)\) with base exceeding \(4eC+1\). Compute \(R^2\) bounding \(\sum_{j<n}\ell(\zeta^jy)^2\) on \(q\le B\) by a Gram comparison. Some rotation of a first has sum of squares at most \(eR^2/n\) on the \(e\) subfield positions. For \(d=\sum_{j<e}\pm\eta^j\), sign averaging gives mean \(q(dy)=e\mu\) and mean squared reading at most \(eR^2/n\). More than half the signs therefore have \(q(dy)\le4e\mu\) and \(|\ell(dy)|\le4R\sqrt{e/n}\). Their readings are distinct by radix inversion. Half the smallest adjacent gap gives an original multiple \(v\) with
\[
 0<\ell(v)\le 4R\sqrt{e/n}/(2^{e-1}-1),\qquad q(v)\le4e\mu .
\]
Enumerate original integer prefixes by increasing least real completion grade in this slab, obtained by completing the square with one interval constraint. Generate the next coordinate lazily along the two monotone integer rays. At each leaf solve SVP on the saturated subfield line of \(v\). One such line contains that first. Stop once the next grade exceeds \(4e\) times the best original grade found. The cost depends on the visited prefixes and distinct line solves, whose number can be exponential at polynomial binary height.

## Intervals at the sibling root

For the unary target \(P=(p,\zeta-a)\), evaluation at \(-a\) maps \(P\) onto \(\mathbf F_p\) with kernel \(G=P\cap(p,\zeta+a)\). The two primes are distinct, so \(NG=p^2\). Put \(X=p^{1/n}\). By AM–GM every nonzero word of \(G\) has coefficient length at least \(X^2\), and Minkowski's cube bound gives \(\lambda_1(P)\le\sqrt n X\). Use the squared cap \(B_0=n\lceil X\rceil^2\). On \(P\) and \(G^\#\), retry the fixed-rank independent-vector routine until it returns nonzero \(h,f\), respectively, with \(\|h\|\le\Phi_n\sqrt n X\) and \(\|f\|\le\Phi_n\sqrt n/X^2\), where \(\Phi_n=O(n)\). Each shortest vector has \(n\) independent rotations, so the cube bound on each lattice gives verified setup in expected quasipolynomial quantum time. Take \(p\) large enough that \(\|h\|<X^2\), making \(s(x)=x(-a)/h(-a)\) well defined. [Short dual rows](../../TIGHT_ORBIT_READINGS.md#short-dual-rows-and-a-continuous-model)

Fix \(c\in\mathbf F_p\) and an integer \(\Delta\ge0\) with \(\sqrt{B_0}+\Delta\|h\|<1/(2\|f\|)\). If \(s(x)=c-e\) with \(|e|\le\Delta\) and \(\|x\|^2\le B_0\), then \(w=x+eh\) lies in \(ch+G\) within this radius. Center the inner products of \(ch\) with the \(n\) rotations of \(f\) modulo one and solve their independent equations for \(w\). Check its coset and radius. A failed check rules out the interval. Otherwise minimize \(\|w-jh\|^2\) over the integers \(|j|\le\Delta\) with \(w-jh\ne0\), by clipping the quadratic's vertex and testing the nearest admissible integers. This tests the whole circular interval at any cap through \(B_0\) in polynomial bit time, including empty intervals. For sufficiently large \(p\), one may take \(\Delta=\Omega(X/(n\Phi_n^2))\). Classical polynomial-time setup instead uses an LLL vector of \(P\) and Babai decoding on an LLL basis of \(G\) at half its least Gram–Schmidt length, allowing \(\Delta\ge 2^{-O(n)}X-1\).

There are many useful centers even when no sibling reading is supplied. Put \(R_0=1/(2\|f\|)\), \(h_i=\zeta^i h\) for \(0\le i<t\le n\), and first solve SVP in \(P\cap V\), where \(V=\operatorname{span}_{\mathbf Q}\{h_i\}\). Choose integers \(M\ge1,J\ge0\) with
\[
 M(M+1)B_0+tJ(J+1)\|h\|^2\le3R_0^2/16,\qquad Q=(2M+1)(2J+1)^t .
\]
For an uncached word \(x\notin V\) through the cap, sample \(d\in[-M,M]\) and \(e_i\in[-J,J]\) independently and uniformly. The mean squared length of \(w=dx+\sum e_i h_i\) is at most \(R_0^2/16\). At least \(3Q/4\) tuples have length \(<R_0/2\) and distinct sibling residues: equal residues force equal short lifts, and the independence of \(x,h_0,\ldots,h_{t-1}\) then fixes the tuple. At least \(5Q/12\) have \(d\ne0\). For their centers the recovered \(w\) puts \(x\) in \(P\cap\operatorname{span}_{\mathbf Q}(w,V)\). Testing that section by ordinary SVP gives bounded-error search time \(2^{O(t+1)}\sqrt{1+p/Q}\operatorname{poly}(n,\log p)\) after setup, including empty caps. At \(t=1\) the verified frame bounds allow \(M=\Omega(X/(n\Phi_n))\), \(J=\Omega(X/(n\Phi_n^2))\) for sufficiently large \(X\), giving \(p^{1/2-1/n}\operatorname{poly}(n,\log p)\).

One can also compare the actual search sizes of projections of every rank \(1\le k\le n\). Assume \(\sqrt{B_0}<R_0\) and \(\|f\|<1/X\). Project \(P\) onto the span of the first \(k\) rotations of \(f\), obtaining \(\Lambda\). Since \(f\in G^\#\setminus P^\#\) and \([P:G]=p\), the projection determines the sibling class. Saturating successive independent projections of rotations of \(h\) gives a basis of \(\Lambda\) with Gram–Schmidt lengths \(l_i\le\|h\|\). At squared grade \(g\le B_0\), enumerate deviations from the nearest successive centers in reverse order. The rectangular address count is
\[
 T_k(g)=\prod_{i=1}^k\bigl(2\lfloor\sqrt g/l_i+1/2\rfloor+1\bigr).
\]
Lift each address to \(P\), center the dual readings in its \(G\)-coset and check the projection, membership and grade. Every word through \(g\) has exactly one address. Quantum decision costs \(O(\sqrt{T_k(g)})\operatorname{poly}(n,\log p)\) after setup and at fixed confidence. Indeed \(\Lambda^\#\) has index \(p\) in the projection dual for \(G\), which contains the chosen rotations of \(f\). Thus \(T_k(B_0)\le[2(\sqrt{B_0}+\|h\|)]^kp\|f\|^k\le(Cn\Phi_n^2)^kp^{1-k/n}\) for an absolute \(C\). Conversely, rotation irreducibility gives every rank-\(k\) sublattice of \(G^\#\) covolume at least \(X^{-2k}\). Hence \(T_k(\mu)\ge (2\sqrt\mu/X)^k X^{n-k}\). When \(\mu\ge cnX^2\) and \(X\ge\sqrt n\), this rectangle has \(\exp(\Omega(n\log n))\) addresses at every rank, even at the minimum.

## Prime height independent of the original presentation

There is a version for which the entire written target in (1) has size polynomial in \(n\) at fixed \(r\), independently of the original input height. First apply deterministic [marked SVP height compression](../../MARKED_SVP_HEIGHT_COMPRESSION.md). It produces a marked lattice of rank \(s\le r\), a nonzero incumbent and an integral metric, together of size \(O((nr)^8)\), and an injection returning its winners to the input. If \(s<r\), add \(r-s\) orthogonal copies of \(R\) weighted by an integer strictly above the compressed incumbent. Each word with an occupied new component is more expensive than that incumbent, so all padded minima are exactly the old ones with zero new coordinates. Apply the reduction above to this rank-\(r\) input. The construction can still enforce any additional lower bound on \(p\) whose written bit length is polynomial in \(n\). The enlarged norm annulus has polynomial bit length in \(n\). The map back to the original presentation may depend on its input height. The compression guarantee concerns the order of grades through the original incumbent.

For \(n=1\), \(R=\mathbf Z\), the same matrix argument uses the single real embedding and rational approximations to the Cholesky diagonal. Choose \(J=d\mathbf Z\) with \(d>0\) and \(x=p/d>0\) for a sufficiently large odd prime, sampled and tested in expected polynomial bit time. The angular step is unnecessary. In all degrees the numerical prime can be exponentially large or larger in \(n\). A table indexed by its \(p\) residues is not a binary-height quasipolynomial solver.
