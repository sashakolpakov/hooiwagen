# Input-derived tensor metrics at growing normalized minimum

Alexander Kolpakov — Advent 2026

**Working manuscript — Chapter \(16.*^{*}\) This chapter constructs a positive integral tag metric from a written Gram on a recognizable growing-minimum family, and on tested rational and dense integral perturbations. It assumes neither a shortest vector nor a supplied tensor chart or successful metric. Every proof is given below. These families are classically solvable; no quantum speedup or general tensor-recognition theorem is asserted. The optional ordinary unit-list composition uses the preceding [integral decoder](INTEGRAL_DECODER.md) and [bootstrap](DUAL_GAUSSIAN_BOOTSTRAP.md).

## 1. Input and conclusion

Write \(q_{G}(x)=x^{T} Gx\) and \(b_{G}(x,y)=x^{T} Gy\). Let \(N=8^{t}, t\ge 1\), and let \(G\) be a written positive integral unimodular Gram matrix. Section 2 gives a deterministic polynomial-bit test which accepts precisely the inputs admitting the following verified chart in the written coordinate ordering:

\begin{align*}
 & G=C_{1} \otimes  \ldots  \otimes  C_{t}, \tag{1}
\end{align*}

where every \(C_{j}\) is a positive integral rank-eight Gram integrally isometric to \(E_8\). In particular, arbitrary integral rechartings of the individual factors are allowed. No assertion is made that the test finds a factorization hidden by an arbitrary global \(\mathrm{GL}_N(\mathbb Z)\) change of coordinates. Denote the original input bit length by \(\beta\).

For every accepted input, set \(P=120^{t}\) and \(D=24^{t}\). We acquire a sparse integer polynomial map \(\Psi :\mathbb Z^{N} \to  \mathbb Z^{P}\) of total degree three, a full ambient congruence source \(S\) which contains every original shortest vector, its ACTUAL value lattice \(\Gamma =\operatorname{span}_{Z} \Psi (S)\), and a positive rational raw Gram \(H_{\mathrm{raw}}\) whose transport to \(\Gamma\) is integral. All shortest tags are units. Their original words are recovered by unique coordinatewise rational cube roots and exact checks. The construction proves

\begin{align*}
 & \det  G=1,    \mu (G)=2^{t}=N^{1/3},    P=N^{\log _{8} 120}. \tag{2}
\end{align*}

The normalized squared minimum therefore grows with \(N\). The source is a union of full original \(D \mathbb Z^{N}\) cosets, not only the decomposable tensor variety and not an unknown finite shell. A direct Newton construction acquires \(\Gamma  \in  \exp (O(\log ^{2}(2N))) \operatorname{poly}(\beta )\) time. A more precise explicit orthogonal-unit argument actually supplies its basis in polynomial time on this family. Ordinary integral unit listing, if used, has dimension \(P\) and cost \(\exp (O(\log ^{2}(2N))) \operatorname{poly}(\beta ,\log (1/\epsilon ))\), with completeness probability at least \(1-\epsilon\). There is also an entirely classical original-word construction on the accepted family.

## 2. Recognizing the written factors without a supplied first

At a stage of dimension \(8m\), partition the current Gram into eight-by-eight blocks of size \(m\). Let \(g\) be the positive \(\operatorname{gcd}\) of the entries of the first diagonal block, and put \(B=G_{11}/g\). Test that every block is an INTEGER scalar \(a_{ij}\) times \(B\), and put \(A=(a_{ij})\). The scalars are obtained by an integer Bezout relation among the entries of the primitive matrix \(B\), followed by exact equality checks. Test that A is positive integral even unimodular of rank eight and that \(B\) is positive integral unimodular. Recurse on \(B\), stopping at rank eight. At each rank-eight factor perform the \(E_8\) chart test below. Accept only after verifying all tensor equalities and all factor charts.

Every genuine factorization (1) passes the scalar-block test: an integral unimodular Gram has content one, so the \(\operatorname{gcd}\) of \(C_{1},11\) times the residual tensor Gram is exactly \(C_{1},11\). The residual tensor remains integral unimodular. Conversely the exact block equalities and accepted factor charts prove (1). All tests use \(\operatorname{gcd}\), integer linear algebra and exact positive-definiteness tests on polynomial-bit matrices.

Here is a fully finite fixed-rank chart test. In standard Euclidean coordinates let \(D_8=\{z \in  \mathbb Z^{8}:\sum  z_{i}\text{ even}\}, h=(1/2,\ldots ,1/2)\), and \(E_8=D_8+Z h\). It is integral and even: \(b(h,z)=\sum  z_{i}/2\) is integral on \(D_8\) and \(q(h)=2\). Its covolume is one, since \(D_8\) has covolume two and \([E_8:D_8]=2\). A fixed norm-two basis is \(h\) together with \(\alpha _{2},\ldots ,\alpha _{8}\), where \(\alpha _{i}=e_{i}-e_{i+1}\) for \(1\le i\le 7\) and \(\alpha _{8}=e_{7}+e_{8}\). In the \(D_8\) basis \(\alpha _{1},\ldots ,\alpha _{8}\), the \(\alpha _{1}\) coefficient of \(h\) is \(1/2\); replacing \(\alpha _{1}\) by \(h\) therefore gives covolume one. Its fixed integral Gram is denoted \(C_{E}\).

Run exact \(3/4-LLL\) on a candidate rank-eight factor, with size reduction \(|\mu _{ij}|\le 1/2\). If this factor is an \(E_8\) copy, its eight independent norm-\(\sqrt{2}\) basis roots imply that the last Gram-Schmidt squared length is at most two: at least one root has a nonzero integer last coefficient. The Lovasz inequalities then give every Gram-Schmidt squared length at most 256. Reject if this upper bound fails. Since their product is the determinant one, every squared length is at least \(256^{-7}=2^{-56}\). A norm-\(\sqrt{2}\) vector has each orthogonal coordinate of magnitude below \(2^{29}\); reverse substitution through the size-reduced triangular basis bounds every integer coordinate by \(2^{36}\). Enumerate this fixed box, retain the norm-two vectors, and test all ordered eight-tuples against \(C_{E}\). A matching tuple has determinant \(\pm 1\) because its Gram and the ambient Gram both have determinant one. It is therefore a verified integral \(E_8\) chart. A true \(E_8\) factor passes; a false input is accepted only if the verified chart actually exists. This enormous but absolute fixed-rank enumeration has polynomial cost in the original height, with no dependence of its exponent on \(t\) or \(\beta\). LLL and the final chart coordinates have polynomial binary height.

## 3. Elementary tensor minimum and all equality cases

The minimum statement is a special \(E\)-type consequence, not a new tensor minimum theorem. We give the elementary \(E_8\) proof to make the family explicit. Let \(M\) be any positive lattice with squared minimum \(\mu\). Under \(E_8 \otimes  M\) inside \(M_{R}^{8}\) its vectors are

\begin{align*}
 & (x_{1}+y/2,\ldots ,x_{8}+y/2), \\
 & x_{i},y \in  M,    \sum _{i} x_{i} \in  2M. \tag{3}
\end{align*}

Indeed \(D_8 \otimes  M\) consists of the integral \(M\)-tuples whose sum is in \(2M\); adjoining \(h \otimes  M\) gives (3). If \(y\) belongs to \(2M\), all eight coordinates lie in \(M\) and their sum is in \(2M\). A vector with only one nonzero coordinate has that coordinate in \(2M\) and squared norm at least \(4\mu\). A vector with at least two nonzero coordinates has norm at least \(2\mu\). Equality \(2\mu\) requires exactly two minimum coordinates which are congruent modulo \(2M\).

If \(y\) does not belong to \(2M\), all doubled coordinates \(c_{i}=2x_{i}+y\) are nonzero in the same class modulo \(2M\). Hence the squared norm is at least \(8\mu /4=2\mu\). Equality requires all \(c_{i}\) to be minimum vectors. Two congruent minimum vectors \(v,w\) must satisfy \(w=\pm v\): otherwise both \((v+w)/2\) and \((v-w)/2\) are nonzero in \(M\), while their squared norms sum to \(\mu\), contradicting the lower bound \(2\mu\). Thus in the equality case all \(c_{i}=\pm v\) for one minimum \(v\). Moreover sum \(c_{i}\) belongs to \(4M\). A minimum vector is primitive, so the number of \(\setminus\) signs is even. The corresponding half-integral sign vector is an \(E_8\) root. In the integral case the same congruent-minimum argument gives a two-coordinate \(E_8\) root tensored with a minimum of \(M\).

Consequently \(\mu (E_8 \otimes  M)=2\mu (M)\), and EVERY minimum is a pure tensor with both factors minimum. Iterating proves (2) and says that every first of (1) is a product of \(E_8\) roots. Standard \(E_8\) has exactly 240 roots: 112 vectors \(\pm e_{i}\pm e_{j}, i<j\), and 128 half-integral sign vectors with an even number of \(\setminus\) signs. Its 120 unoriented root lines and their coordinates are explicitly obtained in every acquired factor chart. This enumeration is fixed dimensional, not an oracle for an unknown original shell.

## 4. The factor cubic metric, including strict positivity

For a rank-eight factor \(C\), write \(\phi (z)=(z^{\alpha})_{|\alpha |=3}\), using all 120 raw homogeneous cubic monomials. Define its rational raw Gram \(H_{C}\) by

\begin{align*}
 & \phi (z)^{T} H_{C} \phi (w) \\
 & = b_{C}(z,w)^{3}/6-q_{C}(z)q_{C}(w)b_{C}(z,w)/24. \tag{4}
\end{align*}

Expanding the displayed bilinear kernel in the two monomial dictionaries acquires \(H_{C}\) exactly; \(24 H_{C}\) is integral in the original factor coordinates. To prove strict positivity, identify cubics with symmetric third tensors on the Euclidean space carrying \(C\). The canonical tensor pairing gives \(b(z,w)^{3}\). The trace map \(T\) has \(T(z^{\otimes 3})=q(z)z\); its adjoint is \(\operatorname{sym}(g\otimes  v)\), and \(TT^{*}=(8+2)I/3\). Thus \(\Vert T\Vert ^{2}=10/3\). The quadratic form in (4) is \((1/6)\Vert v\Vert ^{2}-(1/24)\Vert Tv\Vert ^{2}\), bounded below by \(\Vert v\Vert ^{2}/36\). The identification with raw monomial coordinates is invertible, so \(H_{C}\) is positive definite.

For \(q_{C}(z)=q_{C}(w)=2\) modulo 12, put \(a=q_{C}(z)/2\) and \(a'=q_{C}(w)/2\). Then \(a,a'=1\) modulo 6, and (4) equals \((b^{3}-aa'b)/6\), an integer. On the diagonal it is \(q_{C}(z)^{3}/8\). For roots this is one. Distinct unoriented root lines have \(b\) in {-1,0,1}, and their cubic tags are orthogonal because \((b^{3}-b)/6=0\). Choosing one sign on each line therefore supplies 120 orthogonal units, a real basis of the full cubic feature space.

This is the rank-eight cubic harmonic metric already recorded in the published Gram-correction calibration. Here it is acquired from each input factor and then used on growing original dimension.

## 5. A sparse degree-three tag of the whole original word

Index an original coordinate by \(A=(a_{1},\ldots ,a_{t})\) in \(\{1,\ldots ,8\}^{t}\). A feature index consists of a sorted triple \(a_{j}\le b_{j}\le c_{j}\) at every site \(j\). With global multiindices \(A=(a_{j}), B=(b_{j}), C=(c_{j})\), define

\begin{align*}
 & \Psi _{A,B,C}(X)=X_{A} X_{B} X_{C}, \\
 & A\le B\le C \text{ coordinatewise }. \tag{5}
\end{align*}

There are \(P=120^{t}\) features. They are DISTINCT monomials: their unordered global triple determines A as the coordinatewise minimum, \(C\) as the maximum and \(B\) as the remaining element. Ties only permute identical global indices. In particular, no coefficient averaging or omitted denominator is present. Every coordinate cube \(X_{A}^{3}\) occurs.

On a pure word \(X=z_{1}\) tensor ... tensor \(z_{t}, (5)\) is exactly \(\phi (z_{1})\) tensor ... tensor \(\phi (z_{t})\). Set

\begin{align*}
 & H_{\mathrm{raw}}=H_{C_{1}} \otimes  \ldots  \otimes  H_{C_{t}}, \\
 & p(X)=\Psi (X)^{T} H_{\mathrm{raw}} \Psi (X),    D=24^{t}. \tag{6}
\end{align*}

This is an acquired rational SPD matrix with \(D H_{\mathrm{raw}}\) integral. For a pure \(X\) its value is \(\prod _{j}(q_{C_{j}}(z_{j})^{3}/8)\). Every original first therefore has \(p=1\). The metric factors across the recognized eight-dimensional tensor sites; it is not claimed to be nonfactorizable in every representation. It is distinct from a row-product metric A tensor \(G\) and, for \(t\ge 2\), its original pure function is genuinely NONRADIAL. To see this, choose incomparable multiindices \(A,B\). On \(X=s e_{A}+r e_{B}\) only the coordinate cubes \(s^{3},r^{3}\) survive in (5), so \(p\) has only \(s^{6},s^{3}r^{3},r^{6}\). Writing \(q_{G}(X)=\alpha  s^{2}+2\gamma  sr+\beta  r^{2}, \alpha ,\beta >0\), the coefficient of \(s^{4}r^{2} \in  q_{G}(X)^{3}\) is \(3\alpha ^{2} \beta +12\alpha  \gamma ^{2}>0\). Thus \(p\) cannot be a scalar multiple of \(q_{G}^{3}\).

## 6. Full ambient congruence source and its ACTUAL lattice

For each factor take all \(z_{j}\) in \((Z/DZ)^{8}\) satisfying \(q_{C_{j}}(z_{j})=2\) modulo 12, using coordinate representatives \(0,\ldots ,D-1\). Form \(a=z_{1}\) tensor ... tensor \(z_{t} \in  \mathbb Z^{N}\), and define

\begin{align*}
 & S = \cup _{a} (a+D \mathbb Z^{N}),    \Gamma =\operatorname{span}_{Z} \Psi (S). \tag{7}
\end{align*}

Duplicate cosets may be removed by exact residue comparison. This is a union of full original affine grids, not a promise that its words remain decomposable. Every original minimum is a pure product of factor roots by Section 3. Reducing those roots modulo \(D\) gives one of the displayed \(a\), so every minimum lies in \(S\).

For two representatives \(a,a', (4)--(6)\) give an integer pairing of their tags. Since (5) has integer coefficients, \(\Psi (a+Dz)-\Psi (a)\) belongs to \(D \mathbb Z^{P}\) for every original \(z\). As \(D H_{\mathrm{raw}}\) is integral, expanding the pairing of any two such tags proves that \(H_{\mathrm{raw}}\) is integral on \(\Gamma\). This is bilinear integrality on the ACTUAL source span; it is not inferred from diagonal values alone.

There are at most \(D^{8t}=24^{8t^{2}}\) seed tuples, an \(\exp (O(\log ^{2}(2N)))\) bound. For a direct exact acquisition, use the full ordinary degree-at-most-three monomial dictionary in \(N\) variables. For each seed \(a\), include the finite differences

\begin{align*}
 & \prod _{i} (T_{D e_{i}}-I)^{\alpha _{i}} [\mathrm{monomial} \text{ values } \text{ at } a], \\
 & \alpha _{i}\ge 0,    \sum  \alpha _{i}\le 3. \tag{8}
\end{align*}

Project to the selected coordinates (5) and take an integer image/HNF basis. Higher total differences vanish. The multivariate Newton formula with generalized integer binomial coefficients expresses every integer translate as an INTEGER combination of (8); each difference is itself an integer combination of actual translated values. Thus the result is exactly \(\Gamma\), without saturation. The dictionary and number of differences per seed are \(\binom{N+3}{3}\). At least one seed exists, and a polynomial vanishing on its full affine \(D\)-grid vanishes identically. The distinct monomials (5) are independent, so \(\Gamma\) has full rational rank \(P\). Seed, difference and HNF heights are polynomial in \(N\) and \(\beta\), with a fixed exponent on \(\beta\); the seed-count factor is the displayed QP bound.

There is a sharper exact basis on this accepted family. Choose the 120 root-line representatives in each factor and tensor their cubic tags. By Section 4 these give \(P\) mutually orthogonal units for \(H_{\mathrm{raw}}\). Each is the tag of an actual first in \(S\). Let \(\Gamma _{0}\) be their integer span, with basis matrix \(U\). Then \(\Gamma _{0}\) is unimodular in \(H_{\mathrm{raw}}\), and

\begin{align*}
 & \Gamma _{0} \subset  \Gamma  \subset  \Gamma _{0}\#=\Gamma _{0}, \\
 & \text{ hence } \Gamma =\Gamma _{0} \text{ and } U^{T} H_{\mathrm{raw}} U=I_{P}. \tag{9}
\end{align*}

The second inclusion follows from the already proved pairwise integrality on \(\Gamma\), because \(\Gamma\) contains \(\Gamma _{0}\). This is an exact actual-lattice argument, not substitution of a formal tensor overmodule. The fixed factor root lists and their \(P\) tensor products supply \(U\) in polynomial time and height. The Newton construction independently gives the same lattice without assuming an exact finite-shell value oracle. In particular the source definition (7) remains a full ambient congruence source.

## 7. Primitive tags, complete original readout and an acquired reference

If an original \(X\) is primitive, its coordinate cubes have \(\operatorname{gcd}\) one. They occur among the coordinates of \(\Psi (X)\), so \(\Psi (X)\) is primitive in \(\mathbb Z^{P}\) and consequently in \(\Gamma\). In particular all first tags are primitive; they are also units of the integral Gram (9).

For any unit returned in actual basis coordinates, multiply by \(U\) to obtain its raw tag \(v\). For each A test whether \(v_{A,A,A}\) has a rational cube root and take the unique signed real root \(X_{A}\); rational numerator and denominator must both be perfect cubes. Test \(X \in  \mathbb Z^{N}\), all \(P\) identities \(v=\Psi (X)\), and \(q_{G}(X)=2^{t}\). These exact tests reject false outputs and retain every genuine first tag. Their bit cost is polynomial in \(N,P\) and the written heights. The reader retains the whole original word, not only a projective factorization or a coordinate projection. In (9) there are exactly \(2P\) units, namely +/- the displayed basis tags, so they are in fact all genuine first tags. Listing them classically already solves the accepted inputs; the ordinary quantum unit algorithm is an alternative composition, not a required speedup.

One may take the acquired reference to be \(H=I_{P}\) in actual coordinates: its distance to an integral positive completion is ZERO. Thus the metric-supply premise is proved for the family, not assumed. To exercise the full nearby-correction processor with a distinct reference, there is also an explicit nonzero integer identity. Fix all sites except the first and use the three selected features \(r=X_{A}^{3}, s=X_{A} X_{B}^{2}, t'=X_{A}^{2} X_{B}\), where \(A,B\) differ only at that site. The raw symmetric matrix with entries \(C_{r,s}=C_{s,r}=1, C_{t',t'}=-2\) has \(\Psi (X)^{T} C \Psi (X)=0\) for every original \(X\). Transport \(C\) to \(C_{\Gamma}=U^{T} C U\); it stays integral and nonzero. With \(B_{C}=\sum _{ij} |(C_{\Gamma})_{ij}|\) and

\begin{align*}
 & \eta =1/[4P(B_{C}+1)],    H_{\mathrm{ref}}=I_{P}+\eta  C_{\Gamma}, \tag{10}
\end{align*}

the reference is rational SPD and has Frobenius distance less than \(1/(4P)\) from \(I_{P}\). It has exactly the same pure function \(p\). The full integer identity lattice is acquired from the explicit degree-six product-support equations, including the symmetric off-diagonal factor two. Its nonzero Frobenius content is an even positive integer, by the actual-value even-diagonal lemma in the published correction theorem. Therefore the reference in (10) provably admits \(I_{P}\) inside that theorem's normalized search radius. All of (10) is computed from the input and the acquired source; it is not obtained by supplying a shortest original vector or an unexplained successful Gram. No SDP precision or rounding assumption is used on this family.

## 8. Costs, prior scope and the remaining general question

The elementary recognition uses \(t\) fixed-rank chart tests and polynomial-bit block arithmetic. The sparse degree-three dictionary has \(P=120^{t}\) polynomial features. Every raw Gram and value-basis entry has polynomial binary height in \(N\) and \(\beta\). Explicit root-basis acquisition in (9), matrix transport, the reference (10), and the full product-support identity system all have polynomial cost in \(N\) and \(\beta\); at most \(P(P+1)/2\) distinct polynomial products need be recorded. If instead (8) is used, its cost is \(\exp (O(\log ^{2}(2N))) \operatorname{poly}(\beta )\). Ordinary quantum unit listing has dimension \(P\). The full correction search has dimension at most \(P(P+1)/2\). Both therefore lie in \(\exp (O(\log ^{2}(2N)))\) times a fixed polynomial in original height and logarithmic failure precision. All returned metrics/units and original consistency tests are counted. There is no useful-branch amplitude, Gaussian normalizer, or unknown occupied-shell span in this composition.

Tensor minimum purity is prior \(E\)-type mathematics. The repository's [ORDINARY_HS_TENSOR_READOUT.md](../research-audits/global-unconditional-audit-2026-12-06/ORDINARY_HS_TENSOR_READOUT.md) Section 5 already invokes Kitaoka, and the external local note HIDDEN_RATIONAL_TENSOR_FACTORS.md uses the \(\operatorname{rank}\le 43 E\)-type theorem after acquiring a hidden marked rational tensor chart. The operative statement is also recorded in [Kala--Yatsyna, Theorem 4.2](https://arxiv.org/pdf/1808.02262#page=7). The elementary proof in Section 3 specializes this known phenomenon. It is not claimed as a new minimum theorem. The external hidden-chart acquisition has a marked input and fixed ordinary factor; this note does not import that algorithm or claim arbitrary hidden-chart recognition.

The rank-eight cubic kernel is credited to [INTEGRAL_GRAM_CORRECTION_LATTICES_AND_QUANTUM_METRIC_ACQUISITION.md](../research-audits/global-unconditional-audit-2026-12-06/INTEGRAL_GRAM_CORRECTION_LATTICES_AND_QUANTUM_METRIC_ACQUISITION.md) Section 5, published at commit 4be367048820e218fc733d1815fb3a9c507feb24 (SHA256 c4726f8e697405f0ad7e26b38909659129dcfe52d20fe23548e4b81b2b9ac5b2). The corresponding manuscript gives the full actual-lattice correction and original-reader argument. The present positive extension combines that kernel with a sparse polynomial of the WHOLE original word, the full ambient thickening (7), exact value-lattice equality (9), and input-only recognition. It proves source/metric supply at unbounded normalized minimum on the recognized family. It neither supplies such a reference for arbitrary integral unimodular Grams nor settles the large-bank all-input question. The family is already classically tractable; that fact is part of the conclusion.


## 9. Input-only rounding and dense integral perturbations

The same metric supplier works for a further TESTED family with an original rational Gram \(G\) which need not be unimodular. Round every entry of \(G\) to the nearest integer, using a fixed tie rule, and call the symmetric result \(G_{0}\). Verify \(G_{0}\) by Section 2; otherwise reject this branch. Put \(\mu _{0}=2^{t}\). Acquire rational bounds \(0<a\le b\) and verify by exact rational positive-semidefiniteness tests that

\begin{align*}
 & a G_{0} \le  G \le  b G_{0},    b \mu _{0} < a(\mu _{0}+2). \tag{11}
\end{align*}

These are computed certificates rather than a supplied reference or winner. For example, for \(E=G-G_{0}\) positive semidefinite, use \(a=1\) and \(b=1+\operatorname{tr}(G_{0}^{-1} E)\). More generally compute \(R=\operatorname{tr}((G_{0}^{-1} E)^{2})\); if \(R<1/(\mu _{0}+1)^{2}\), choose a rational \(\delta\) with \(\sqrt{R}\le \delta <1/(\mu _{0}+1)\), and use \(a=1-\delta ,b=1+\delta\). Such a \(\delta\) is acquired by rational bisection using squared comparisons, at polynomial bit cost: the strict rational gap has polynomial binary height. The selfadjoint similarity \(G_{0}^{-1}/2 E G_{0}^{-1}/2\) has squared Frobenius norm \(R\), so these bounds hold. Each proposed bound and (11) is independently checked; failure rejects this branch, not the lattice problem.

Because \(G_{0}\) is even, every nonzero word outside its first shell has \(q_{G_{0}}\ge \mu _{0}+2\). Such a word has original norm at least \(a(\mu _{0}+2)\), whereas every reference first has original norm at most \(b \mu _{0}\). Therefore EVERY \(G\)-first lies among the \(2P\) reference firsts. Construct \(S, \Psi , \Gamma\) and the integral metric from \(G_{0}\) exactly as above. All original firsts are still retained as units. In this branch replace the final test \(q_{G}=2^{t}\) by comparison of the ORIGINAL \(q_{G}\) over all recovered reference firsts; no reference-grade equality is asserted for \(G\). The common source and metric remain completely acquired. Furthermore

\begin{align*}
 & \mu (G)/(\det  G)^{1/N} \ge  (a/b) \mu _{0}, \tag{12}
\end{align*}

since \(\mu (G)\ge a \mu _{0}\) and \(\det (G)^{1/N}\le b\). Clearing a common denominator of \(G\) preserves this normalized minimum and the readout construction at the known scale; it does not by itself give an algorithm to recognize an unknown scale from a bare integral Gram.

There is an explicit bare-INTEGRAL dense family for which the scale is also acquired. Given an integral \(G\), let \(v=(1,\ldots ,1)^{T}, J=vv^{T}, m=\operatorname{content}(G-J)\), and \(G_{0}=(G-J)/m\). Accept this branch only if \(m>2, G_{0}\) passes Section 2, and

\begin{align*}
 & \delta =(v^{T} G_{0}^{-1} v)/m,    \delta  \mu _{0}<2. \tag{13}
\end{align*}

All data in (13) are rational functions or integer gcds of the original input. The verified equality \(G=m G_{0}+J\) and Cauchy--Schwarz give \(G_{0}\le G/m\le (1+\delta )G_{0}\). Thus (11) holds for \(G/m\) with \(a=1,b=1+\delta\), all \(G\)-firsts occur in the same acquired reference shell, and the normalized minimum is at least \(\mu _{0}/(1+\delta )\). For each recognized \(G_{0}\) there are arbitrarily large integers \(m\) satisfying (13), with their binary length fully charged. No first vector or scalar is supplied. The branch is generally nonunimodular. For \(t\ge 2\) its displayed Gram is not a written Kronecker product across the first eight-coordinate factor: its blocks are \(m(C_{1})_{ij} B+J_{N/8}\), where the residual positive full-rank \(B\) and the rank-one all-ones matrix \(J_{N/8}\) are linearly independent. A single tensor factorization would require all coefficient pairs \((m(C_{1})_{ij},1)\) to be proportional, forcing all entries of \(C_{1}\) equal, contrary to positive definiteness. This is a verified dense original-metric enlargement of the family, not arbitrary global tensor-chart or hidden-scale acquisition. All root comparisons and certificate tests are classical and polynomial in \(N\) and the original bits.
