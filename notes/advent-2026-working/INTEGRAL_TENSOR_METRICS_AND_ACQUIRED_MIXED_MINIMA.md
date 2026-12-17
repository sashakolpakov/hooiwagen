# Integral tensor metrics and acquired mixed minimum vectors

Alexander Kolpakov — Advent 2026

**Working manuscript — Chapter \(17.*^{*}\) This chapter gives three complete constructions on a recognized family of original integral lattices. Part \(I\) acquires a positive integral cubic metric and its actual source lattice before obtaining any shortest vector. An elementary tensor-rank argument proves all minimum retention for even rank-eight factors of determinant at most eight. Part II constructs a simpler integral envelope and a polynomial classical reader, and identifies the precise pure unit-tag locus. Part III changes the tag polynomial by an input-acquired integer shear, retaining every original minimum and producing genuinely mixed tensor words on the same actual source lattice.

A **first vector** means a nonzero vector achieving the squared minimum. \(A **\text{ pure }\) tensor** is a single product of vectors in the displayed tensor factors. The written coordinate chart and each recognition test are part of the statements. These are positive metric-supply results with growing normalized minimum, and the accepted families are classically solvable. They do not assert unrestricted metric supply, arbitrary hidden-chart recognition, or a quantum speedup.

The three parts retain their own equation numbers. The optional ordinary quantum unit-list call in Part \(I\) uses the previously proved [integral decoder](INTEGRAL_DECODER.md) and [bootstrap](DUAL_GAUSSIAN_BOOTSTRAP.md). Part II removes that call on the present family by a complete fixed-dimensional classical computation. The earlier \(E_8\)-specific construction appears in [Chapter 16](RECOGNIZED_TENSOR_METRIC_SUPPLY.md).

## Part I. Acquiring rank-eight tensor metrics before roots

### I.1. Input, acceptance and conclusion

Let \(G\) be a positive integral Gram matrix in its original integer coordinates, of dimension \(N=8^{t}, t\ge 1\), and total written binary height \(\beta\). We give an input-only recognition test for

\begin{align*}
 & G=C_{1} \otimes  \ldots  \otimes  C_{t}, \\
 & C_{i} \text{ integral }, \text{ positive } \text{ definite }, \text{ even }, \operatorname{rank} 8, \\
 & 1\le \det  C_{i}\le 8. \tag{1}
\end{align*}

Even means that every diagonal entry is even. The test refers to the written coordinate order; it does not recover arbitrary hidden \(\mathrm{GL}_N(\mathbb Z)\) tensor charts. No factor or original shortest vector is supplied. On acceptance the construction acquires an integer-coefficient degree-three map \(\Psi :\mathbb Z^{N}\to \mathbb Z^{P}, P=120^{t}\), a union \(S\) of full original congruence classes, its ACTUAL lattice \(\Gamma =\operatorname{span}_{Z} \Psi (S)\), and a positive integral Gram on \(\Gamma\). Every original first belongs to \(S\) and has tag norm one. An ordinary unit-list call followed by coordinate-cube tests recovers every original first, and therefore an original shortest vector.

The squared minimum and normalized squared minimum obey

\begin{align*}
 & \mu (G)=2^{t}=N^{1/3}, \\
 & \mu (G)/(\det  G)^{1/N} \ge  N^{5/24}. \tag{2}
\end{align*}

The exact acquisition has \(\exp (O(\log ^{2}(2N)))\) times a fixed polynomial in \(\beta\) cost. The optional ordinary quantum unit-list composition has the same QP dimension dependence and a fixed original-height exponent. Numerical residue enumeration and all returned candidates are included. These inputs need not be unimodular.

Every factor in (1) has content one: if its entries have common divisor \(g\), then \(g^{8}\) divides its positive determinant, so \(g=1\). To recognize (1), partition a nonterminal Gram into 8 by 8 blocks of size \(m=N/8\). Let \(g\) be the positive content of its top-left block and \(B=G_{11}/g\). Use Bezout coefficients of \(B\)'s entries to acquire the candidate integer scalars \(a_{ij}\), and verify every block equals \(a_{ij} B\) exactly. Test \(A=(a_{ij})\) for positivity, even integrality and determinant between one and eight. Recurse on \(B\). At dimension eight perform just these tests. Reject any failure. On true inputs (1), the remaining tensor \(B\) has content one, and this procedure recovers the factors exactly. The products of entry-content ideals show that tensor products of primitive integer matrices are primitive. This proves completeness on the stated written-order family and soundness by the reconstructed equality. All tests are rational or integer linear algebra of polynomial bit cost. No root enumeration occurs.

### I.2. Elementary purity when one factor has rank at most eight

Write \(V_{r}\) for the volume of the Euclidean unit ball in \(R^{r}\). If an \(r\)-dimensional lattice has squared minimum \(m\) and Gram determinant \(\Delta\), the open ball of radius \(\sqrt{m}/2\) injects into its real torus: two congruent points would differ by a nonzero lattice vector of length strictly less than \(\sqrt{m}\). Comparing volumes gives

\begin{align*}
 & \Delta ^{1/r} \ge  m/h_{r}, \\
 & h_{r}=4/V_{r}^{2/r}. \tag{3}
\end{align*}

This is the elementary packing form of the usual Minkowski bound; it follows directly by integrating over a fundamental domain, with no enumeration assumption.

For \(2\le r\le 8\) one has \(h_{r}^{2}<r\). Here is a complete numerical reduction using exact ball volumes; the right column is the equivalent inequality.

| \(r\) | \(V_{r}\) | \(h_{r}^{2}<r\) is equivalent to |
|---|---|---|
| 2 | \(\pi\) | \(\pi ^{2}>8\) |
| 3 | \(4\pi /3\) | \(\pi ^{4}>48\) |
| 4 | \(\pi ^{2}/2\) | \(\pi ^{2}>8\) |
| 5 | \(8\pi ^{2}/15\) | \(\pi ^{8}>20736/5\) |
| 6 | \(\pi ^{3}/6\) | \(\pi ^{6}>2048/3\) |
| 7 | \(16\pi ^{3}/105\) | \(\pi ^{12}>207360000/343\) |
| 8 | \(\pi ^{4}/24\) | \(\pi ^{4}>96\) |

All follow from \(\pi ^{4}>96\), itself implied by \(\pi >157/50\). For example \(\pi ^{6}>96*8=768>2048/3; \pi ^{8}>96^{2}>20736/5\); and \(\pi ^{12}>96^{3}>207360000/343\). Thus no approximate computation is part of the proof.

Let \(A,B\) be positive lattices with rank \(A\le 8\), and let \(z\) be a tensor of rational matrix rank \(r\ge 2\). In integer bases, choose an HNF basis of the column lattice of its integer coefficient matrix. Expressing its columns in that basis gives an integer rank factorization. Consequently

\begin{align*}
 & z=\sum _{i=1}^{r} a_{i} \otimes  b_{i}
\end{align*}

with \(a_{i}\) integral and independent in A and \(b_{i}\) integral and independent in \(B\). Let \(G_{A},G_{B}\) be their \(r\) by \(r\) positive Gram matrices. The squared tensor norm is \(\operatorname{tr}(G_{A} G_{B})\). Applying AM–GM to the positive eigenvalues of \(G_{A}^{1/2} G_{B} G_{A}^{1/2}\), then (3) to the two integral sublattices, gives

\begin{align*}
 & q(z)\ge r(\det  G_{A} \det  G_{B})^{1/r} \\
 & \ge [r/h_{r}^{2}] \mu (A)\mu (B)>\mu (A)\mu (B). \tag{4}
\end{align*}

A rank-one tensor also has an integral rank-one factorization, and its norm is at least \(\mu (A)\mu (B)\), with equality attained by first vectors in both factors. Thus

\begin{align*}
 & \mu (A \otimes  B)=\mu (A)\mu (B), \\
 & \text{ every } \text{ first } \text{ is } a \text{ pure } \prod  \text{ of } \text{ first } \text{ vectors }. \tag{5}
\end{align*}

This proves the full purity assertion needed here for any rank-at-most-eight first factor; the second factor is unrestricted. It is stronger than an existence-only pure-minimum assertion.

For an even positive rank-eight \(C\) with \(\det  C\le 8, (3)\) and \(V_{8}=\pi ^{4}/24>\sqrt{8}\) imply \(\mu (C)<4\). Even integrality and positivity give \(\mu (C)\ge 2\), hence \(\mu (C)=2\). Iterating (5) proves that every first of (1) is \(z_{1}\) tensor ... tensor \(z_{t}\) with \(q_{C_{i}}(z_{i})=2\). The tensor determinant identity gives

\begin{align*}
 & (\det  G)^{1/N}=\prod _{i}(\det  C_{i})^{1/8}\le 8^{t/8},
\end{align*}

which proves (2). This argument establishes existence and purity without finding any factor root.

### I.3. The input-derived positive cubic metric

For any rank-eight \(C\) let \(\phi (z)\) be all 120 raw homogeneous degree-three monomials in eight variables. Define the rational symmetric raw Gram \(H_{C}\) by the bilinear polynomial identity

\begin{align*}
 & \phi (z)^{T} H_{C} \phi (w) \\
 & = b_{C}(z,w)^{3}/6-q_{C}(z)q_{C}(w)b_{C}(z,w)/24. \tag{6}
\end{align*}

Expanding both monomial dictionaries acquires \(H_{C}\) exactly, and \(24 H_{C}\) has integer entries. To prove positive definiteness, identify the feature space with symmetric third tensors on the Euclidean space with metric \(C\). The tensor norm pairs pure cubes by \(b_{C}(z,w)^{3}\). Contraction \(T\) has \(T(z^{\otimes 3})=q_{C}(z)z\); its adjoint is the symmetrization of the metric tensor with a vector. The three contractions give \(TT^{*}=(8+2)I/3\), so \(\Vert T\Vert ^{2}=10/3\). Therefore (6) is at least

\begin{align*}
 & (1/6)\Vert v\Vert ^{2}-(1/24)(10/3)\Vert v\Vert ^{2}=\Vert v\Vert ^{2}/36.
\end{align*}

The passage to raw monomials is invertible, and \(H_{C}\) is strictly positive.

If \(q_{C}(z)=q_{C}(w)=2\) modulo 12, write \(q_{C}(z)=2a,q_{C}(w)=2a'\), with \(a,a'=1\) modulo 6. Formula (6) becomes \((b^{3}-aa'b)/6\), which is an integer because \(b^{3}-b\) is divisible by six. Its pure diagonal is \(q_{C}(z)^{3}/8\); every factor first therefore has tag norm one. No root count, root basis, unimodularity or saturation inference is used.

Index an original coordinate by A in \(\{1,\ldots ,8\}^{t}\). For each site choose \(a_{i}\le b_{i}\le c_{i}\); form global multiindices \(A=(a_{i}), B=(b_{i}), C=(c_{i})\), and put

\begin{align*}
 & \Psi _{A,B,C}(X)=X_{A} X_{B} X_{C}, \\
 & P=120^{t}, \\
 & H_{\mathrm{raw}}=H_{C_{1}} \otimes  \ldots  \otimes  H_{C_{t}}, D=24^{t}. \tag{7}
\end{align*}

These are distinct integer monomials: each unordered global triple in this dictionary has its unique coordinatewise minimum, middle and maximum. All original coordinate cubes occur. On a pure \(X= \otimes _{i} z_{i}\), the vector \(\Psi (X)\) is \(\otimes _{i} \phi (z_{i})\). Thus \(H_{\mathrm{raw}}\) is acquired, rational \(\mathrm{SPD}, D H_{\mathrm{raw}}\) is integral, and every original first has pure value one.

For \(t\ge 2\) the pure function is nonradial on the original whole vector space. Choose incomparable original multiindices \(A,B\) and restrict \(X\) to \(s e_{A}+r e_{B}\). Only their two cubes survive in (7), so its squared tag norm has monomials \(s^{6},s^{3}r^{3},r^{6}\) only. If \(q_{G}(X)=\alpha  s^{2}+2\gamma  sr+\beta  r^{2}, \alpha ,\beta >0\), the coefficient of \(s^{4}r^{2} \in  q_{G}(X)^{3}\) is \(3\alpha ^{2} \beta +12\alpha  \gamma ^{2}>0\). Therefore the tag norm is not a scalar multiple of \(q_{G}^{3}\). The Gram still factors over the acquired rank-eight sites; no claim of representation-independent nonfactorizability is intended.

### I.4. Full ambient congruence source and exact value acquisition

For every factor enumerate \(z_{i}\) in \((Z/DZ)^{8}\) with \(q_{C_{i}}(z_{i})=2\) modulo 12, using representatives \(0,\ldots ,D-1\). Form each original seed \(a=\otimes _{i} z_{i}\), and define

\begin{align*}
 & S=\cup _{a}(a+D \mathbb Z^{N}), \\
 & \Gamma =\operatorname{span}_{Z} \Psi (S). \tag{8}
\end{align*}

One may deduplicate a modulo \(D\). Each factor list is nonempty because its minimum is two, although no such minimum is found or used in constructing the list. Every original first belongs to \(S\) by (5). The source contains full original affine grids; its general points need not be pure tensors.

Pairings of seed tags are products of the integers from (6). For any original integer \(x\), the difference \(\Psi (a+Dx)-\Psi (a)\) belongs to \(D \mathbb Z^{P}\). Because \(D H_{\mathrm{raw}}\) is integral, expanding the pairing of two arbitrary translated tags proves \(H_{\mathrm{raw}}\) is bilinearly integral on \(\Gamma\). This proves actual-source integrality before making any assertion about its lattice basis.

There are at most \(D^{8t}=24^{8t^{2}}\) seed tuples. For each seed and each multiindex \(\alpha\) of total degree at most three, acquire

\begin{align*}
 & \Delta _{D e_{1}}^{\alpha _{1}}\ldots \Delta _{D e_{N}}^{\alpha _{N}} \Psi (a), \\
 & \Delta _{v} f(x)=f(x+v)-f(x). \tag{9}
\end{align*}

All higher total differences vanish. The multivariate Newton formula expresses every \(\Psi (a+Dx)\), for \(x \in  \mathbb Z^{N}\) including negative coordinates, as an integer combination of (9), since all generalized binomial coefficients are integers. Conversely every difference is an integer combination of translated actual values. Integer image/HNF of these columns therefore acquires \(\Gamma\) EXACTLY, without saturation or a finite-shell span oracle. At most \(\binom{N+3}{3}\) differences are needed per seed; evaluating the full degree-at-most-three monomial dictionary and projecting is an equivalent implementation.

A nonempty full affine grid is Zariski dense, and the monomials (7) are distinct. Thus \(\Gamma\) has rational rank \(P\). Let \(U\) be its acquired integer basis matrix. The actual Gram

\begin{align*}
 & H=U^{T} H_{\mathrm{raw}} U \tag{10}
\end{align*}

is positive definite and integral. This construction does not substitute the formal tensor product of separate factor value modules for \(\Gamma\). Nor does it assert \(\Gamma\) is generated by first tags or that \(H\) is unimodular. In particular the orthogonal-root-basis shortcut available for \(E_8\) is not used here.

### I.5. Original readout and complete costs

Apply ordinary integral unit listing to \((\Gamma ,H)\) in its acquired basis. For each returned unit \(v\), put \(w=Uv\) in the raw feature coordinates. For every original coordinate \(A\), its cube is \(w_{A,A,A}\); test its unique signed rational cube root \(X_{A}\) exactly, require \(X_{A}\) integer, and then test all identities \(w=\Psi (X)\) and \(q_{G}(X)=2^{t}\). False units are discarded. Every original first tag survives every test. Cube tests and all evaluations have polynomial bit cost in \(N,P\) and the acquired heights. No factorization of an unknown original word, simultaneous choice among cubic roots, or projective-shell inversion is left unpaid.

All original firsts are primitive; the included coordinate cubes show that their tags have ambient content one and hence are primitive also in \(\Gamma\). Independently, unit norm in an integral lattice gives primitivity. A positive integral lattice of rank \(P\) has at most \(2P\) unit vectors: two distinct unit vectors other than opposites have integer inner product of absolute value less than one and so are orthogonal. Thus the total returned-unit and consistency work is polynomial after the unit-list call. This count is a consequence, not an acquired first-basis premise.

Input recognition is polynomial in \(N,\beta\). \(P=120^{t}=N^{\log _{8} 120}\) is polynomial in \(N\); all raw Gram matrices, degree-three differences and selected-cube maps have explicit polynomial-sized descriptions. Seed coordinates have bit length \(O(t \log  D)\), and finite differences use degree three and step \(D\). HNF and matrix transport have cost polynomial in their full written size, with a fixed exponent on \(\beta\). The only combinatorial source factor is \(D^{8t}=\exp (O(\log ^{2}(2N)))\). Ordinary unit listing has cost \(P^{O}(\log  P)\) times a fixed polynomial in its written height and logarithmic failure precision. These costs establish the stated QP original-size bound. Every residue, no-match recognition branch and false returned tag is charged; there is no occupied-address measurement or unknown shell-normalization input.

This is a positive metric supplier with growing normalized minimum, not only a processor conditioned on a successful metric. It covers the exact accepted written family (1). Fixed-dimensional factor SVP also makes the family classically solvable, so no speedup is claimed. The extension beyond the \(E_8\)-specific proof is structural: no acquired shortest-root basis, \(E_8\) recognition or root classification is required to define the full source, the positive metric or its actual lattice. Arbitrary input metric supply, arbitrary hidden tensor charts and general minimum-retaining cap acquisition remain separate open tasks.

### I.6. Sources and algorithmic contract

The sparse cubic dictionary, factor kernel, full ambient congruence thickening and Newton acquisition extend [Chapter 16](RECOGNIZED_TENSOR_METRIC_SUPPLY.md). Every ingredient used from that construction is proved again above. The low-rank packing and trace argument supplies elementary complete tensor purity; no \(E\)-type theorem or root classification is an operative dependency.

The optional ordinary integral unit-list contract is primary Theorem \(1.4(a,d)\), with its complete working-manuscript construction in the [integral decoder](INTEGRAL_DECODER.md) and [bootstrap](DUAL_GAUSSIAN_BOOTSTRAP.md). It is used with its integral positive-Gram and bounded-error completeness scope; no new quantum circuit claim is made here. Exact HNF, positive rational linear algebra and integer perfect-cube tests are ordinary polynomial-bit operations.

## Part II. Integral envelopes, classical readout and complete unit purity

### II.1. Acquired factor envelopes

Let \(C_{1},\ldots ,C_{t}\) be positive even integral rank-eight Grams, \(G=\otimes _{i} C_{i}, N=8^{t}\), and \(P=120^{t}\). Let \(\phi _{i}\) contain all raw cubic monomials in eight coordinates, and let \(H_{i}\) be the positive rational Gram defined by

\begin{align*}
 & \langle \phi _{i}(z),\phi _{i}(w)\rangle _{H_{i}} \\
 & =b_{i}(z,w)^{3}/6-q_{i}(z)q_{i}(w)b_{i}(z,w)/24. \tag{1}
\end{align*}

As proved in Part \(I, 24 H_{i}\) is integral and \(H_{i}\) is SPD: the contraction operator on symmetric third tensors has squared norm \(10/3\), so (1) is bounded below by the canonical tensor norm divided by 36. If \(q_{i}(z),q_{i}(w)=2\) modulo 12, (1) is an integer.

Acquire the following FULL-RANK integral lattice in raw cubic space:

\begin{align*}
 & \Lambda _{i} = \operatorname{span}_{Z}\{\phi _{i}(z):q_{i}(z)=2 \bmod 12\} \\
 & +24 \mathbb Z^{120}. \tag{2}
\end{align*}

Only the \(24^{8}\) residue representatives are needed in the first summand: \(\phi _{i}(z+24v)-\phi _{i}(z)\) belongs to \(24 \mathbb Z^{120}\). Their tags and the columns \(24e_{j}\) give an exact integer image/HNF basis \(U_{i}\). This is fixed-dimensional, input-only acquisition. It uses no roots, minima or proposed successful metric.

The Gram \(U_{i}^{T} H_{i} U_{i}\) is integral and positive definite. Source-source pairings are integral by (1). Source/\(24e_j\) pairings are integral because \(24H_{i}\) is integral, and \(24e_{j}/24e_{k}\) pairings are integral for the same reason. These checks apply to every generator pair, not just to diagonal values. The added \(24\mathbb Z^{120}\) guarantees full rank even if the first residue list is empty.

For the selected monomials of Part \(I\), write

\begin{align*}
 & \Psi _{A,B,C}(X)=X_{A} X_{B} X_{C}, \\
 & A\le B\le C \text{ coordinatewise }, \\
 & H_{\mathrm{prod}}=\otimes _{i} H_{i},   D=24^{t}. \tag{3}
\end{align*}

Let \(S\) be the union of \(a+D \mathbb Z^{N}\) over all pure seeds \(a=\otimes _{i} z_{i}\) with \(q_{i}(z_{i})=2\) modulo 12, and let \(\Gamma =\operatorname{span}_{Z} \Psi (S)\) be its ACTUAL value lattice. In particular \(S\) is not restricted to pure words. The integral tensor product

\begin{align*}
 & \Lambda _{\mathrm{prod}}=\otimes _{i} \Lambda _{i} \tag{4}
\end{align*}

contains every seed tag \(\otimes _{i} \phi _{i}(z_{i})\). It also contains \(D \mathbb Z^{P}\) because each factor contains \(24\mathbb Z^{120}\). Since \(\Psi\) has integer coefficients, \(\Psi (a+Dx)-\Psi (a)\) lies in \(D \mathbb Z^{P}\). Therefore

\begin{align*}
 & \Gamma  \subset  \Lambda _{\mathrm{prod}}. \tag{5}
\end{align*}

This is a proved integral overmodule inclusion, not an identification with the actual source image. The tensor-product Gram is integral SPD on (4), and the tensor of the acquired bases \(U_{i}\) gives its exact basis. There is no global residue enumeration in this envelope acquisition.

### II.2. Units in an integral tensor product are pure

Let \(A,B\) be positive integral lattices. For any nonzero tensor \(v\) of rational tensor rank \(r\), an integer rank factorization of its coefficient matrix supplies independent integral \(a_{1},\ldots ,a_{r}\) and \(b_{1},\ldots ,b_{r}\) with \(v=\sum _{i} a_{i} \otimes  b_{i}\). To obtain such a factorization, take an HNF basis of the integer column lattice and express all columns in that basis. The two resulting Gram matrices \(G_{A},G_{B}\) are positive integral matrices; their positive determinants are integers and hence at least one. Thus

\begin{align*}
 & q(v)=\operatorname{tr}(G_{A} G_{B}) \\
 & \ge r(\det  G_{A} \det  G_{B})^{1/r}\ge r. \tag{6}
\end{align*}

If \(v\) is a unit, \(r=1\). Its two integral factors have positive integer squared norms whose product is one, so both are units. Iteration proves that EVERY unit of \(\Lambda _{\mathrm{prod}}\) is a product of units of its factors. This uses integrality, not a small-rank tensor-purity theorem or semistability.

Now suppose \(X\) is an original integer word in \(S\) with \(p(X)=\Psi (X)^{T} H_{\mathrm{prod}} \Psi (X)=1\). By \((5)--(6), \Psi (X)=\otimes _{i} u_{i}\) for nonzero factor units \(u_{i} \in  \Lambda _{i}\). Every coordinate cube \(X_{A}^{3}\) is present in \(\Psi\). Let \(d_{i,a}\) be the diagonal-cube coordinate of \(u_{i}\), and take its unique signed real cube root \(y_{i,a}\). Then

\begin{align*}
 & X_{a_{1},\ldots ,a_{t}}^{3}=\prod _{i} d_{i,a_{i}} \\
 & \implies  X_{a_{1},\ldots ,a_{t}}=\prod _{i} y_{i,a_{i}}. \tag{7}
\end{align*}

No factor diagonal vector is identically zero, since \(X\) is nonzero. Hence \(X\) has real tensor rank one. The polynomial flattening minors are rational, so its rational tensor rank is also one; applying the integer rank-factorization argument successively gives an integral factorization \(X=\otimes _{i} z_{i}\) with all \(z_{i}\) nonzero. Using the pure diagonal in (1),

\begin{align*}
 & 1=p(X)=\prod _{i} q_{i}(z_{i})^{3}/8. \tag{8}
\end{align*}

Each \(q_{i}(z_{i})\) is a positive even integer. Therefore every \(q_{i}(z_{i})=2\). Conversely every such product belongs to \(S\) and has \(p=1\). We have proved the exact locus identity

\begin{align*}
 & \{X \in  S:p(X)=1\} \\
 & =\{\otimes _{i} z_{i}:q_{i}(z_{i})=2 \text{ for } \text{ every } i\}. \tag{9}
\end{align*}

This result holds for arbitrary positive even rank-eight factors, including factors with no roots (then both sides are empty). No determinant bound, \(E_8\) overlattice, root-basis completeness or primitivity assumption is needed for (9).

### II.3. Polynomial classical acquisition and original readout

A positive integral lattice of fixed rank 120 has a polynomial-bit algorithm listing all its norm-one vectors. For completeness, LLL its actual integral Gram with parameter \(3/4\). Its first basis vector has squared norm at least one. The Lovasz inequalities imply every Gram-Schmidt squared length is at least \(2^{-119}\). Reverse-coordinate enumeration in the centered closed unit ball therefore has at most \((1+2^{61})^{120}\) branches, an absolute constant. At each step use exact rational squared-distance comparisons, including the boundary. Standard LLL and enumeration bit bounds are polynomial in the written Gram height; there is no dependence on the numerical size of that Gram in the branch count. At most 240 units are returned, because distinct unit lines are orthogonal in an integral lattice.

Perform this computation on every acquired \(\Lambda _{i}\). For each raw factor unit \(u_{i}\), take the unique signed rational cube roots of its eight cube coordinates, require them to be integers, verify all 120 cubic identities \(u_{i}=\phi _{i}(z_{i})\), and test \(q_{i}(z_{i})=2\). This recovers every factor root and rejects all false factor units. It acquires the metric (2) first, and obtains roots only by decoding its units; no shortest-root basis or supplied factor minimum is a premise.

Choose one sign on each retained factor root line and form all tensor products with an overall sign. There are at most \(2*120^{t}=2P\) outputs. They are original integer words, and are exactly the genuine unit-tag words in (9). One can additionally apply the complete original cube reader directly to a tensor of factor units; (7)--(9) prove the same soundness. Thus the envelope does not introduce any unpaid unit ghosts or source-address search.

All factor residue lists have at most \(24^{8}\) entries, an absolute constant; their coordinates and bases are bounded-height integers independent of the height of \(C_{i}\), while \(H_{i}\) has polynomial written height in \(C_{i}\). The \(t\) factor unit lists, their \(\mathrm{HNF}/LLL\) operations, tensor bases, and at most \(2P\) original outputs have polynomial cost in \(N\) and the total original bit length, with an absolute fixed exponent. This is a theoretical fixed-dimension bound; the constants from dimension 120 and \(24^{8}\) are not claimed to be small.

For the accepted written family of Part \(I\), namely even rank-eight factors with \(\det  C_{i}\le 8\), its elementary packing proof gives \(\mu (C_{i})=2\) and EVERY original first pure. Consequently (9) is exactly the original first shell, and this polynomial classical procedure solves that accepted family. The normalized minimum lower bound remains \(N^{5/24}\). Acquisition of the ACTUAL \(\Gamma\) by Newton/HNF is still available at its separately proved QP cost, but is unnecessary for this sound envelope reader. The polynomial algorithm does not assert \(\Gamma =\Lambda _{\mathrm{prod}}\) or that either lattice is unimodular.

### II.4. Exact scope of same-polynomial Gram corrections

Suppose \(H'\) is any positive integral Gram on the actual \(\Gamma\) with the same pure function on \(S\), meaning \(\Psi (X)^{T} H' \Psi (X)=p(X)\) for every \(X\) in \(S\). Then a genuine unit-tag word for \(H'\) satisfies \(p(X)=1\) and is therefore one of the pure words in (9). This conclusion does not depend on how \(H'\) is acquired, on its distance from \(H_{\mathrm{prod}}\), or on the dimension of the allowed correction space. In particular any Gram correction whose quadratic value vanishes on every source tag cannot turn a mixed word of the PRESENT \(S\) into a unit tag. The assertion is about genuine original tags; \(H'\) may have other unit vectors failing the original cube identities.

This settles a design question for this specific polynomial and congruence source. It does not constrain different pure polynomials, new source models without inclusion (5), nonintegral-reference transitions or other tag maps. A construction aimed at genuinely mixed minima must change one of those ingredients, and must prove its own original-word retention. There is no general quantum lower-bound claim.

### II.5. Relation to Part I

Part \(I\) supplies the cubic kernel, selected dictionary and the proved factor-minimum and first-purity statements for the \(\det \le 8\) application. Their relevant formulas are restated here. The envelope, unit-purity and classical readout arguments in this part are complete and do not use a quantum subroutine, an \(E\)-type theorem or an acquired shortest-root basis. The actual Newton value-lattice construction of Part \(I\) remains valid; the envelope is a separately proved alternative for sound readout.

## Part III. Input-acquired shears and mixed minimum tags

### III.1. The recognized original-input family

Let \(N=8^{t}\) with \(t\ge 2\). Index coordinates by \(\{1,\ldots ,8\}^{t}\) in the usual lexicographic product order, and let

\begin{align*}
 & a=(1,\ldots ,1),  b=(8,\ldots ,8),  D=24^{t}, \\
 & T_{\tau}=I+\tau  e_{a} e_{b}^{T},   \tau  \in  D Z, \\
 & G=T_{\tau}^{-T} G_{0} T_{\tau}^{-1}, \\
 & G_{0}=C_{1} \otimes  \ldots  \otimes  C_{t}. \tag{1}
\end{align*}

Each \(C_{i}\) is a positive even integral rank-eight Gram with determinant between one and eight. All data on the right are to be acquired from the bare original positive integral Gram \(G\); neither \(\tau\), the factors nor a minimum is supplied. Since \((e_{a} e_{b}^{T})^{2}=0, T_{\tau}\) has integer inverse \(T_{-\tau}\) and determinant one. Consequently \(G\) is integral and has the same determinant and minimum as \(G_{0}\).

The theorem of Part \(I\) gives \(\mu (G_{0})=2^{t}\), every \(G_{0}\)-first is a pure product of factor roots of norm two, and

\begin{align*}
 & \mu (G)/(\det  G)^{1/N}\ge N^{5/24}. \tag{2}
\end{align*}

Here and below 'pure' refers to the written product-coordinate tensor structure. Nonzero \(\tau\) produces genuine mixed firsts whenever all \((C_{i})_{8,8}=2\), as proved in Section III.5. The algorithm accepts the general family (1); that extra diagonal condition is an optional explicit mixed-word certificate.

### III.2. Recognition without a supplied shear or winner

Put \(m=N/8\ge 8\) and partition \(G\) into 8 by 8 blocks of size \(m\). In (1), only the global row and column \(b\) differ from \(G_{0}\), since

\begin{align*}
 & G=G_{0}-\tau (E_{ba} G_{0}+G_{0} E_{ab}) \\
 & +\tau ^{2} (G_{0})_{aa} E_{bb}. \tag{3}
\end{align*}

In particular the top-left \(m\) by \(m\) block is unchanged. Take its positive content \(g\) and set \(B=G_{11}/g\). For every block \((i,j)\), its internal (1,1) entry also avoids the global index \(b\), including block(8,8), because \(m\ge 8\). Thus form the candidate

\begin{align*}
 & c_{ij}=G_{[(i-1)m+1,(j-1)m+1]}/B_{11}. \tag{4}
\end{align*}

Require all \(c_{ij}\) integers and \(C_{1}=(c_{ij})\) positive even integral of determinant at most eight. Apply the exact written-order factor test from Part \(I\) to \(B\), and reject on failure. It uses primitive block content and exact scalar-block equalities recursively, with only positive/even/determinant tests at rank eight. This recovers candidates \(C_{2},\ldots ,C_{t}\) and \(G_{0}=C_{1} \otimes B\). Finally set

\begin{align*}
 & \tau =((G_{0})_{ab}-G_{ab})/(G_{0})_{aa} \tag{5}
\end{align*}

and require \(\tau\) integer, \(\tau\) divisible by \(D\), and the complete equality (3). Reject any failure. On a true input (1), every factor and every remaining tensor block has content one, so the first block content is exactly \((C_{1})_{11}\); hence \(B\) and (4) recover the intended factors. Formula (5) recovers \(\tau\). Conversely successful final verification proves exactly (1).

This is an input-only recognition algorithm with no numerical \(\tau\) scan. Its arithmetic is polynomial in \(N\) and the original written bit length \(\beta\). The recovered blocks and rational quotients have polynomial binary height; arbitrary binary size of \(\tau\) is charged through that height. The restriction \(t\ge 2\) is necessary for this particular untouched-entry argument; no claim about the \(t=1\) extraction formula is made. If \(\tau\) is nonzero, \(G\) itself cannot satisfy the same written-order tensor form: its untouched first block and block first entries would reconstruct \(G_{0}\), whereas (5) gives \(G_{ab}\ne (G_{0})_{ab}\). No general hidden-chart recognition is inferred.

### III.3. A dictionary automorphism that preserves the actual source

Use the selected cubic feature map from Part \(I\),

\begin{align*}
 & \Psi _{A,B,C}(X)=X_{A} X_{B} X_{C}, \\
 & A\le B\le C \text{ coordinatewise },     P=120^{t}. \tag{6}
\end{align*}

The dictionary consists of all multichains of length three in the coordinate product order. The coordinate a is below every coordinate, and \(b\) is above every coordinate. Substituting \(X_{a}+\tau  X_{b}\) for \(X_{a}\) in any dictionary monomial replaces some copies of a by \(b\); after reordering, the resulting triple is still a multichain. Therefore exact polynomial expansion gives

\begin{align*}
 & \Psi (T_{\tau} X)=U_{\tau} \Psi (X), \\
 & U_{\tau} \text{ integral }, U_{\tau}^{-1}=U_{-\tau}. \tag{7}
\end{align*}

The inverse identity follows by composing the substitutions. Each cubic contributes at most four terms, with coefficients \(\binom{3}{j}\tau^{j}\) or the corresponding lower exponent, so \(U_{\tau}\) is acquired with polynomial work in \(P\) and \(\log (2+|\tau |)\). It is a unipotent integer automorphism; no full ambient cubic dictionary expansion is required.

Let \(S\) be the full ambient congruence source acquired from \(G_{0}\): it is the union of \(a_{0}+D \mathbb Z^{N}\) over all pure seeds \(a_{0}=\otimes _{i} z_{i}\) with \(q_{C_{i}}(z_{i})=2\) modulo 12. Let \(\Gamma =\operatorname{span}_{Z} \Psi (S)\), with the actual unsaturated image basis obtained by the prior exact degree-three Newton/HNF construction. Because \(\tau\) is divisible by \(D, T_{\tau}\) is the identity modulo \(D\), and so

\begin{align*}
 & T_{\tau} S=S, \\
 & U_{\tau} \Gamma =\Gamma . \tag{8}
\end{align*}

Both inclusions use the inverse with \(-\tau\). The equality concerns the ACTUAL value lattice, not the tensor overmodule. In particular no new source residues or guessed minimum directions are needed.

### III.4. Acquired oblique integral metric and complete retention

For each factor acquire the cubic kernel \(H_{i}\) from Part \(I\), with pairing \(b_{i}(z,w)^{3}/6-q_{i}(z)q_{i}(w)b_{i}(z,w)/24\), and put \(H_{0}=\otimes _{i} H_{i}\) in the raw selected coordinates. The prior proof gives SPD and bilinear integrality on \(\Gamma\). Define

\begin{align*}
 & H_{\tau}=U_{\tau}^{-T} H_{0} U_{\tau}^{-1}, \\
 & p_{\tau}(X)=\Psi (X)^{T} H_{\tau} \Psi (X)=p_{0}(T_{\tau}^{-1}X). \tag{9}
\end{align*}

This is an acquired rational SPD form integral on \(\Gamma\) by (8). Explicitly, for an acquired actual basis \(V\) of \(\Gamma , W_{\tau}=V^{-1}U_{\tau} V\) belongs to \(\mathrm{GL}_P(\mathbb Z)\). The actual matrix of (9) is \(W_{\tau}^{-T}(V^{T} H_{0} V)W_{\tau}^{-1}\), an integer positive Gram. The difference from \(V^{T} H_{0} V\) is therefore an acquired integer symmetric correction on the actual value lattice.

Every original \(G\)-first \(X\) has \(Y=T_{\tau}^{-1}X a G_{0}\)-first. The purity theorem of Part \(I\) puts \(Y \in  S\) and gives \(p_{0}(Y)=1\). Equation (8) puts \(X\) in the SAME \(S\), and (9) gives \(p_{\tau}(X)=1\). This retains ALL original firsts without choosing a winner, a factor root or a minimum-bearing residue class. Conversely the exact genuine-unit locus theorem of Part II for \(p_{0}\) gives

\begin{align*}
 & \{X \in  S:p_{\tau}(X)=1\} \\
 & =T_{\tau}\{\otimes _{i} z_{i}:q_{C_{i}}(z_{i})=2 \text{ for } \text{ all } i\}, \tag{10}
\end{align*}

which is exactly the original first shell. This use of the earlier envelope theorem is a proved polynomial-locus statement; it does not replace \(\Gamma\) by its formal tensor envelope.

One complete readout is ordinary integral unit listing in \((\Gamma ,H_{\tau})\), followed by the original signed cube tests, all selected-feature identities and \(q_{G}(X)=2^{t}\). These filters reject false units and retain every first. There is also a polynomial classical route: acquire the factor envelopes \(\Lambda _{i}=\operatorname{span} \phi _{i}(q_{i}=2 \bmod 12)+24\mathbb Z^{120}\), list their fixed-rank units, keep only genuine root tags by the cube reader, form their products \(Y\), and output \(T_{\tau} Y\). This is exactly the factor algorithm of Part II followed by the acquired integer shear. It gives all firsts with at most \(2P\) outputs. The lattice \(U_{\tau}(\otimes _{i} \Lambda _{i})\) is an integral overmodule of \(\Gamma\) for \(H_{\tau}\) and supplies the same sound alternative; equality with \(\Gamma\) is not asserted.

### III.5. Explicit mixed units and the changed pure polynomial

Assume \(\tau \ne 0\) and all \((C_{i})_{8,8}=2\). Then \(e_{b}\) is \(a G_{0}\)-first and

\begin{align*}
 & X_{*}=T_{\tau} e_{b}=e_{b}+\tau  e_{a} \tag{11}
\end{align*}

is an original \(G\)-first and belongs to \(S\). It is NOT a pure tensor: the flattening separating the first site from the other \(t-1\) sites has \(a 2\) by 2 minor equal to \(\tau\), up to sign, supported on the all-one and all-eight indices. Its rank is two. Thus (9) is a genuine integral positive metric on the unchanged actual \(\Gamma\) with a mixed original unit tag.

This mixed vector is a consequence and a simple certificate, not an input to acquisition; the algorithm protects every first, including those it has not yet read. The optional diagonal tests and (11) merely demonstrate that the accepted class goes beyond pure words in the original tensor coordinates.

The envelope theorem of Part II says \(p_{0}\) has only pure genuine units on \(S\). Since \(X_{*}\) is mixed and nonzero, \(p_{0}(X_{*})\) is an integer at least two, while \(p_{\tau}(X_{*})=1\). Hence \(H_{\tau}-H_{0}\) has nonzero quadratic value on \(\Psi (X_{*})\), so it does not annihilate that tag and does not lie in the same-\(p\) Veronese identity kernel. This is intentionally a CHANGE of the pure polynomial, not a purported escape from the same-polynomial purity theorem. It is exactly the source-preserving, nonannihilating oblique correction sought here.

### III.6. Heights and scope

The value source, actual Newton/HNF acquisition and \(P\)-dimensional matrices have the already proved \(\exp (O(\log ^{2}(2N))) \operatorname{poly}(\beta )\) cost, with a fixed original-height exponent. Expanding \(U_{\tau}\) and \(U_{-\tau}\) uses powers only up to three, so all additional coefficient heights are polynomial in \(\beta\) and log \(N\), even when \(|\tau |\) is numerically enormous. Exact basis transport, positive-Gram verification and all original coordinate-cube tests have the same fixed bit-cost scope. The optional ordinary quantum unit call has \(P^{O}(\log  P)\) dependence and logarithmic failure amplification; its outputs are checked exactly. The factor-envelope classical route is polynomial in \(N,\beta\), with its stated fixed-dimension constants. No useful-address amplitude, unknown shell span, numerical \(\tau\) enumeration or uncharged condition number enters.

The original form remains a known-to-the-algorithm, input-recognized isometric image of the structured reference. This supplies a concrete mixed-minimum family and an actual-lattice metric correction, including arbitrary binary shears and growing normalized minimum. It does not solve unrestricted SVP or arbitrary hidden tensor recognition. No larger shear group, extra low-rank family or perturbation promise is used.

Parts \(I\) and II contain the complete factor-purity, kernel, full-source, actual-image and unit-reader proofs used here. This part gives the full endpoint-chain substitution, untouched-entry recognition and original-word composition. Its changed polynomial and actual-lattice transport are distinct from Part II's same-polynomial restriction.
