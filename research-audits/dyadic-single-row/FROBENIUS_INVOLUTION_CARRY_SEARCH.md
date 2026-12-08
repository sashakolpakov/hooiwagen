# Exact mixed-fiber search from a bounded Frobenius norm

Alexander Kolpakov

Let \(L\) be a rational Euclidean lattice of rank \(D=2d\) with squared minimum \(\mu\). Suppose an integral automorphism \(U\) satisfies \(U^2=1\) and \(\operatorname{tr}U=0\). Write \(R_0^2=\|U\|_{\rm HS}^2/D\) in the physical metric. For every \(B\ge0\), the search visits at most
\[
 \left(2+16(B/\mu)(1+R_0^2)\right)^{d/2}
\]
different projected lattice points of relaxed squared cost at most \(B\). Every visited fiber admits exact optimization in dimension \(d\). At bounded \(R_0\), this gives a deterministic \(2^{O(d)}\operatorname{poly}(\text{input bits})\) exact shortest-vector search after acquiring \(U\). A bounded largest singular value is unnecessary. A family below separates this average from every bounded largest-singular-value test and from enumerating real-field scalar projections on the same lattices.

## Physical packing for an oblique projection

Set \(V_\pm=\ker(U\mp1)\), \(W=L\cap V_+\), \(\Pi=(1-U)/2\), and \(P=\Pi L\subset V_-\). Both real spaces have dimension \(d\). Each nonzero point \(p\in P\) has physical length at least \(\sqrt\mu/2\), since \(2p\in L\). Give \(P\) the Schur norm \(q_S(p)=\min\{q(x):\Pi x=p,\ x\in L_{\mathbb R}\}\). This differs from the inherited physical norm on \(V_-\) when the eigenspaces meet obliquely. Its closed \(B\)-ball is the image of the physical ball of radius \(\sqrt B\) under \(\Pi\). In an orthonormal output chart its semiaxes are \(\sqrt B\,s_j\), with \(s_1,\ldots,s_d\) the nonzero singular values of \(\Pi\).

Around each lattice point of this image place a physical ball of radius \(\rho=\sqrt\mu/4\). Their interiors are disjoint. Their union is in the sum of the image ellipsoid and the \(\rho\)-ball. Testing support functions in every direction by Cauchy–Schwarz puts this sum inside the ellipsoid with semiaxes \(\sqrt{2(Bs_j^2+\rho^2)}\). Comparing volumes gives
\[
 \#\{p\in P:q_S(p)\le B\}
 \ \le\ \prod_{j=1}^d\sqrt{2+32(B/\mu)s_j^2}.
\]
In particular the computation charges the inexpensive projected points even when their best integral completion misses the cap. Since \(\sum s_j^2=(D+\|U\|_{\rm HS}^2-2\operatorname{tr}U)/4\), arithmetic–geometric mean gives the stated bound. In written coordinates \(\|U\|_{\rm HS}^2=\operatorname{tr}(G^{-1}U^{\mathsf T}GU)\) exactly.

Integer normal forms give bases of \(P,W\) and an integral lift for each projected point. The orthogonal projection of any such lift to \(V_+\) specifies a shifted CVP on \(W\). Its closest vector gives the least source energy in that fiber after adding the Schur term. Use nonzero SVP on \(W\) at \(p=0\). Starting from this actual incumbent, enumerate \(P\) in increasing Schur norm using its Voronoi neighbors. Every nonzero lattice point has a neighbor of strictly smaller norm, because it violates a facet of the Voronoi cell of zero. Stop when the next relaxed grade reaches the incumbent. A winning fiber is priced by grade \(\mu\), including the case when the zero fiber already wins. Thus the unknown-\(\mu\) algorithm charges only \(1+\#\{p:q_S(p)\le\mu\}\) extracted points. Deterministic Voronoi preprocessing, all neighbor probes and the shifted CVPs each cost \(2^{O(d)}\operatorname{poly}(\text{bits})\). The decision search through a supplied \(B\) uses the corresponding \(B\)-bound and also certifies an empty cap. For the whole first shell continue through equality, returning all closest lifts in each winning nonzero fiber and all shortest lifts at zero. A closest-vector fiber has at most \(2^d\) ties by the midpoint argument modulo \(2W\). The existing exact Voronoi enumeration returns them within the same singly exponential factor. [Schur search and ordering](REAL_GLUE_CARRY_SEARCH.md) · [Exact SVP, CVP and Voronoi algorithms](https://epubs.siam.org/doi/10.1137/100811970)

## Finding a cut on a marked input

An explicit Gaussian module basis of any \(i\)-stable lattice gives an integral trace-zero involution by conjugating its Gaussian coefficients. Gaussian Hermite form computes such a basis in polynomial bit time. Its physical Frobenius norm is directly testable and can depend on the basis. For unary native data there is a stronger acquisition result. Write \(K=\mathbb Q(\zeta_{2n})\), \(n\ge4\) dyadic, \(E=\mathbb Q(\zeta^2)\), and \(\tau(\zeta)=-\zeta\). From \(G,J\) alone, the conductor-square-root algorithm lists every integral \(\tau\)-semilinear involution \(U\) with \(R_0^2\) below any fixed bound strictly less than 4, in bounded-error quantum \(n^{O(\log n)}\operatorname{poly}(\text{input bits})\) time. It uses the two possible reductions modulo \(2I\) of such an involution in a fractional ideal chart, affine lattice decoding, and exact verification. The relation \(UJ=-JU\) interchanges its eigenspaces by \(J\), ensuring zero trace. This applies to nonprincipal ideals. The ideal-class requirement \([I]=[\tau I]\) can fail. Any returned map gives the mixed-fiber solver above, including in the ramified case when an exact minimum on one eigenspace can be too large. [Conductor-square-root acquisition, scope and ramified example](../../CONDUCTOR_SQUARE_ROOT_LIFTS.md#finding-a-near-isometric-involution-on-a-rank-one-input) · [Exact-isometry fold](../../CONDUCTOR_FOLD.md)

## Nonfree inputs with one large embedding

Put \(m=[E:\mathbb Q]=n/2\). In \(E\) choose a unitary fractional ideal \(J_0\) in a class of the subgroup \((1-\mathrm{conj})\mathrm{Cl}(E)\), so \(J_0\bar J_0=O_E\). In \(K\) take \(I=(1-\zeta)J_0O_K\). Its canonical covolume is 2, by the two orthogonal copies of \(J_0\) in \(J_0O_K\) and the norm of \(1-\zeta\). Also \(\tau I=I\). For the physical metric \(q_\alpha(x)=\operatorname{av}_K(\alpha x\bar x)\), choose a weight \(\alpha\in K^+\) with the following positive real embeddings. One is \(M+O(m^{-2})\), with \(M=\lfloor m/\lceil\log_2 m\rceil\rfloor\), and all others are between \(1\) and \(1+3/m^2\). These requirements are for sufficiently large \(m\). They use polynomial bits. Start with targets \(M\) and \(1+2/m^2\), invert the real cosine transform in the basis \(1,\zeta^j+\zeta^{-j}\), \(1\le j<m\), and approximate each coefficient with error at most \(m^{-4}/4\). The entries of the embedding matrix have absolute value at most 2, and its columns are orthogonal, of squared normalized lengths 1 and 2. The rounding and the trigonometric evaluations with guard bits have polynomial cost. Multiplying the Gram by a common rational denominator gives the integral version with all comparisons unchanged.

In the literal chart \(U=\tau\) is integral. Its normalized squared Frobenius norm is \(\operatorname{av}_K(\alpha/\tau\alpha)=1+O(1/\log m)\), because \(\tau\) swaps the exceptional real embedding with an ordinary one. Thus the full-input acquisition finds an involution qualifying for the packing theorem. In contrast, consider any integral \(\tau\)-semilinear involution on this same source. It is \(u\tau\) with \(u\in O_K^\times\), since \(\tau I=I\). Let \(\kappa\) be its squared operator norm. Its squared singular values are \(|\sigma u|^2\sigma(\alpha/\tau\alpha)\); its inverse is itself, giving the two-sided interval \([1/\kappa,\kappa]\). Consequently
\[
 \|u\|_{\rm coeff}^2
 =\operatorname{av}_K(u\bar u)
 \le \kappa\operatorname{av}_K(\tau\alpha/\alpha)
 =O(\kappa).
\]
Integrality in the negacyclic power basis gives \(\max_\sigma|\sigma u|\le\|u\|_1\le\|u\|_{\rm coeff}^2\). At the place paired with the exceptional one, the lower singular-value bound forces \(|\sigma u|^2\gg M/\kappa\). Hence **every** such involution has \(\kappa\gg M^{1/3}\). The joint algorithm retains its \(2^{O(n)}\) bound with small average distortion throughout this family.

The comparison with real-field scalar carry enumeration holds on a proportion \(1-e^{-\Omega(m)}\) of the unitary classes of \(J_0\). The downstairs class minimum theorem gives \(\mu_{\rm coeff}(J_0)\gg m\). Since \(\alpha\ge1\) at every place, \(I\subset J_0O_K\) and its latter canonical norm splits into two copies, \(\mu_\alpha(I)\gg n\). The squared determinant scale of \(I\) is \(g=2^{2/n}\operatorname{GM}_K(\alpha)=1+o(1)\) before clearing denominators. In particular the normalized minimum stays linear. [Class size, high minima and polynomial-bit representatives](../../IDEAL_CLASS_MINIMUM.md)

For every rational phase \(c\in K^\times\) with \(c\bar c=1\), write \((c)\bar I/I=D_1/\bar D_1\) in lowest ideal terms. The reflection defect is \(ND_1=[I:I\cap c\bar I]\). Taking the \(K/E\) norm in the class group gives
\[
 [N_{K/E}D_1/\overline{N_{K/E}D_1}]=[J_0]^{-4}.
\]
Indeed conjugation changes \(1-\zeta\) only by a unit, the norm of an extended ideal is its square, and \([\bar J_0]=[J_0]^{-1}\). Fourth powering is injective on the odd-order unitary subgroup downstairs. Each integral \(E\)-ideal \(N_{K/E}D_1\) consequently covers at most one class. That subgroup has cardinality \(m^{m/4}e^{O(m)}\), whereas there are at most \(X e^{O(m)}\) integral \(E\)-ideals of norm \(\le X\) in this range. Hence, outside an exponentially small fraction, **all** phases simultaneously have \(ND_1\ge m^{m/4}e^{-O(m)}\). The preceding class minimum event holds simultaneously by a union bound. Such \(I\) are nonprincipal: principality upstairs would give \([J_0]^2=1\) downstairs.

The scalar-carry volume bound now forces \(n^{n/16}e^{-O(n)}\) distinct projected keys of Schur grade at most \(\mu/4\) for every real-field scalar slope, including an input-dependent one. The non-scalar conductor involution gives an exact singly exponential computation on the same written instances, even after an arbitrary unimodular basis change. This comparison concerns the specified explicit carry readouts. The existence or acquisition of a bounded-Frobenius non-scalar involution on unrestricted unary inputs remains open. [Orthogonal carry lower bound](REAL_GLUE_CARRY_SEARCH.md#what-scalar-directions-cost-on-high-minimum-unary-inputs) · [Ideal count and reflection defect](REFLECTION_CHILD_PRICING.md)

## A denominator constraint in the canonical cyclic chart

On an arbitrary canonical unitary class an input algorithm supplies an isometric representative \(I'=B/\bar B\), with \(I'\cap R=B\) and \(R/B=\mathbb Z/q\) additively cyclic. The canonical metric is Euclidean in the power basis of the coefficient cube \(R\). If an integral trace-zero involution \(T\) on \(I'\) has denominator \(h\) on this cube, then
\[
 \|T\|_{\rm HS}^2/n\ \ge\ \mu(I')/(8h^2).
\]
In fact \(A=hT\) preserves both \(I'\) and \(R\), hence \(B\). On \(R/B\) its additive action is scalar. Thus for any two power-basis columns \(e_j,e_k\), the difference \(Ae_j-\zeta^{j-k}Ae_k\) belongs to \(B\subset I'\). Whenever the two column lengths are strictly below \(\sqrt{\mu(I')}/2\), this difference vanishes. If more than half the columns were that short, \(A\) would agree with multiplication by a single field element \(f\) on more than half a basis. Then \(\operatorname{rank}(A-f)<n/2\) and \(\operatorname{rank}(A^2-f^2)<n\) by \(A^2-f^2=A(A-f)+(A-f)f\). Since \(A^2=h^2\) and a nonzero multiplication is nonsingular, \(f=\pm h\). This contradicts \(\operatorname{rank}(A\mp h)=n/2\). At least half the columns contribute the claimed lower bound.

The least \(h\) divides \(q^2\), as \(qR\subset I'\subset q^{-1}R\). On canonical linear-minimum examples a bounded-average returned cut therefore needs \(h\gg\sqrt n\). If the rough cyclic-pencil option is used, any such nontrivial denominator must include a prime from the chosen rough quotient. This particular chart condition leaves open high-denominator constructions with small bit length. [Canonical cyclic presentation and coefficient metric](CANONICAL_UNITARY_LOW_RANK_GRAM.md)
