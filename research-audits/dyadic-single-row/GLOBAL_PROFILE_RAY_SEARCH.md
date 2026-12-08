# Searching a ray of Hermitian values in the original metric

Let \(K=\mathbb Q(\zeta_{2n})\), \(R=\mathbb Z[\zeta_{2n}]\), with \(n\ge2\) dyadic. A rank-one marked integral lattice has a fractional ideal chart \(I\) with squared length \(q(w)=\operatorname{av}(\alpha w\bar w)\), where \(\operatorname{av}=\operatorname{Tr}_{K/\mathbb Q}/n\). A rational cyclic basis for the marking gives \(I\), and the written pairings determine \(\alpha\) by linear equations. Integral pairings against every rotation imply \(P=\alpha I\bar I\subset R\). Changing coordinates from the orthonormal coefficient basis gives \(NP=\det G\). Write \(g=(NP)^{1/n}\).

**Result.** Given a totally positive \(h_0\in K^+\) and a squared cap \(B\), one can construct lower-dimensional lattices in the original metric containing every word below or at the cap whose Hermitian value lies in \(\mathbb Q h_0\). If this includes an original minimum, minimizing on the list finds an original minimum. A single list handles every admissible rational multiplier. The guide is additional input. The earlier bounded-profile theorem already recognizes the entire lattice for favorable unweighted profiles; the guide here can have full degree and can change under the automorphism used in the search. [Bounded profile descent](../../BOUNDED_PROFILE_DESCENT.md) · [Isometry tower recognition](../../ISOMETRY_TOWER_RECOGNITION.md)

## Constructing the list

Intersect \(P\) with \(\mathbb Q h_0\) by integer lattice arithmetic and let \(h_*\) be its positive primitive generator. A qualifying profile is \(t h_*\) with integer \(1\le t\le T=\lfloor B/\operatorname{av}(h_*)\rfloor\). Put \(D_*=(h_*)P^{-1}\) and \(\eta=\operatorname{av}(h_*)/g\). The ideal is integral and conjugation invariant. AM–GM gives \(1\le ND_*\le\eta^n\). Return an empty list if \(T=0\).

Choose a dyadic \(b\mid n\), \(b\ge2\), with \(T<2b-1\). When no proper cut works, use the full lattice. Otherwise \(\sigma:\zeta\mapsto\zeta^{1+2b}\) generates the Galois group over \(K_b=\mathbb Q(\zeta^{n/b})\). All prime ideals above \(p\le T\) are individually fixed by \(\sigma\). For odd \(p\equiv1\bmod4\) the cutoff degree is \(2^{v_2(p-1)-1}\), and for \(p\equiv3\bmod4\) it is \(2^{v_2(p+1)}\). Both are at most \(b\) here. There is only one prime above two. [Prime decomposition calculation](../../BOUNDED_PROFILE_DESCENT.md)

For a qualifying \(w\), let \(A=(w)I^{-1}\). Then \(A\bar A=(t)D_*\). At primes moved by \(\sigma\), enumerate ideals \(E\) such that \(E\bar E=D_*^{\rm mov}\), using zero exponents off this moving part. At a conjugate pair of exponent \(e\) choose \((i,e-i)\) for \(0\le i\le e\). A conjugation-fixed prime requires even \(e\) and receives \(e/2\). Every possible moving part of \(A\) occurs. Its remaining primes are fixed individually, so for the true choice \(A/\sigma A=E/\sigma E\). The quotient includes the translated denominator even when the support of \(D_*\) changes under \(\sigma\).

For each choice form
\[
 D=(I/\sigma I)(E/\sigma E),\qquad v=(h_*/\sigma h_*)(\sigma\alpha/\alpha).
\]
Check \(D\bar D=vR\) and run the prescribed-generator test for \((D,v)\). A true choice passes because \(u_0=w/\sigma w\) generates \(D\) and \(u_0\bar u_0=v\). A returned generator \(u\) differs from \(u_0\) by a unit of absolute value one in all embeddings, hence by a root of unity. [Lenstra–Silverberg, Theorem 1.3](https://arxiv.org/abs/1706.07373)

For each of the \(2n\) roots \(\epsilon\), compute \(W_\epsilon=\ker(1-\epsilon u\sigma)\) by rational linear algebra. A nonzero kernel is a \(K_b\)-line, since the ratio of two nonzero solutions is fixed by \(\sigma\). Saturate \(I\cap W_\epsilon\) and restrict the original Gram matrix to this rank-\(b\) lattice. A true choice retains \(w\). Every returned child word belongs to \(I\). This proves the global-minimum guarantee even when the shortest child word lies off the supplied ray. Without that guarantee a nonempty list supplies a valid upper bound.

## Cost

There are \(M=\prod(e+1)\) allocations at most, over the moving conjugate pairs. Each odd prime ideal has norm at least \(2n+1\) since its residue field contains a primitive \(2n\)-th root of unity. Both sites in a pair occur in \(D_*\). Hence
\[
 \log_2 M\le\sum e\le\frac{\log ND_*}{2\log(2n+1)}
 \le\frac{n\log\eta}{2\log(2n+1)}.
\]
Quantum integer factoring of \(ND_*\) and verified finite-field polynomial factoring give the prime ideals in polynomial bit cost with bounded error. With the factors supplied the direct search takes \(M2^{O(b)}\operatorname{poly}(S)\), including failed branches, for total written input and guide length \(S\). Quantum minimum finding can instead index the allocations by mixed-radix digits and use \(O(\sqrt M)\) evaluations with polynomial overhead. Each evaluation examines all \(2n\) kernels and includes an empty-branch sentinel. Repetition reduces the child solver error sufficiently for reversible evaluation.

For a universal cap take \(B/g=\min\bigl(n,2[(n+2)/(2V_{\rm low})]^{2/n}\bigr)\), where \(V_{\rm low}=(314/100)^{n/2}/(n/2)!\). Minkowski's first theorem on the cube gives the first term. For the second, normalize the shortest length to one. For \(k\) centers within \(1/\sqrt2\) of a point the sum of squared pair distances is at least \(k(k-1)/2\). This sum is \(k\) times the sum of the squared offsets minus the squared norm of their sum. Thus the translates of \((1-2\|x\|^2)_+\) sum to at most one. Integrating over a fundamental region gives the second bound with the actual unit-ball volume, which exceeds \(V_{\rm low}\). Floor tests use exact comparisons of rational powers.

Stirling gives \(B/g<.12n\) for all sufficiently large \(n\). Consequently \(b=n/16\) always suffices at those degrees, and the least admissible \(b\) is \(O(1+n/\eta)\). For \(\eta\le\log n\) one has \(M=2^{o(n)}\) and \(b\le n/16\). For \(\log n<\eta\le .12n\) one has \(b=o(n)\) and \(\sqrt M\le2^{n/4+o(n)}\). With a \(2^{b+o(b)}\) bounded-error exact child solver the quantum cost for a supplied ray is therefore at most \(2^{n/4+o(n)}\operatorname{poly}(S)\). This is an exponential bound. A quasipolynomial list of guides would suffice if it both retained a global minimum and had quasipolynomial total child and allocation cost. [Exact SVP by discrete Gaussian sampling](https://arxiv.org/abs/1412.7994)

## Why a feasible guide can fail

For \(R=\mathbb Z[\zeta_8]\), \(I=R,\alpha=1\), the minimum is one, attained exactly by the signed axes. The primitive ray generator \(h_*=5+2\sqrt2\) is represented by \(1+2\zeta_8\). At the cut \(b=2\), every successful generator satisfies \(u\bar u=(5+2\sqrt2)/(5-2\sqrt2)\ne1\). Hence no kernel on that branch contains a signed axis: the ratio of an axis to its conjugate under \(\sigma\) is a root of unity. Feasibility alone gives no shortest-word guarantee. With the universal cap this guide can instead be discarded immediately by its trace.

## A test of guide acquisition from the written basis

Interlocutor asked whether knowing a represented value was enough. Trace tested the stronger proposal of combining several such values. The following all-degree example also covers the metric coefficient itself and an arbitrary bounded search in the given coordinates.

Fix \(n\ge4\) dyadic, \(I=R\), \(\zeta=\zeta_{2n}\) at its usual complex embedding, and let \(\tau\zeta=-\zeta\). Set
\[
 \gamma=5-(\zeta+\zeta^{-1}),\qquad
 e=1+\zeta+\zeta^2=(1-\zeta^3)/(1-\zeta),\qquad
 \alpha=e\bar e\,\gamma .
\]
The integer \(e\) is a unit since the numerator and denominator have the same field norm. Multiplication by \(e\) identifies \(q_\alpha\) with \(q_\gamma\) on \(R\). In the latter metric the signed monomials have grade five. Every other nonzero word has coefficient squared norm at least two and costs more than six since every conjugate of \(\gamma\) exceeds three. Thus all minima of the input have exactly one Hermitian profile, \(\gamma\).

Choose any integer \(A\ge1\), put \(B_1=10n(A+1)\), and present the unimodular basis
\[
 v_0=1+\zeta,\qquad v_j=B_1^jv_0+\zeta^j\quad(1\le j<n).
\]
Subtracting multiples of \(v_0\) recovers the coefficient basis with its first vector replaced by \(1+\zeta\), which proves unimodularity. The presentation takes polynomially many bits in \(n,\log(A+1)\). For \(v=\sum z_jv_j\ne0\), \(|z_j|\le A\), put \(c=\sum_j B_1^jz_j\). If the largest nonzero index \(k\) is positive, then
\[
 |c|\ge B_1^k-A(B_1^k-1)/(B_1-1)>B_1^k/2.
\]
The remainder \(v-cv_0\) has absolute value at most \(nA\) at either embedding. Since \(|1+\zeta|-|1-\zeta|>1\) for \(n\ge4\), this gives \(|v|>|\tau v|\). For \(k=0\) the same inequality follows directly.

Write \(h(v)=\alpha v\bar v\). At the chosen embedding, \(|e|>|\tau e|\) since the two absolute values are \(|1+2\cos(\pi/n)|\) and \(|1-2\cos(\pi/n)|\). Hence both \(\alpha/\gamma\) and every \(h(v)/\gamma\) above are strictly greater than their \(\tau\)-conjugates. Every totally positive \(\tau\)-invariant guide \(a\) has the same strict inequality for \(a/\gamma\), since \(\gamma<\tau\gamma\). These guides include positive half-turn and full Galois averages of the basis-word profiles. The strict inequality survives every nonzero nonnegative rational combination of all these guides.

If a child for guide \(h\) contains a winner \(w\), its defining equation forces \(h/(\alpha w\bar w)=h/\gamma\) to be fixed by \(\sigma\). Every nontrivial standard subgroup \(\langle\sigma\rangle\) contains \(\tau\). The strict inequality therefore excludes every winner in every child from the specified guides, including the possibility of recovering a winning word with a profile different from the guide. The example concerns these choices in the written coordinates. Changing basis or recovering the displayed unit \(e\) is possible on this example. The claim places no limit on algorithms using other information from \(G,J\).

### Finite checks

In degree four, with original metric \(\alpha=3+\sqrt2\), take guides \(\alpha\) and \(\alpha(5+2\sqrt2)\). Direct coefficient enumeration for multipliers one and two gives respectively 8, 8, 16 and 16 words, with original squared energies 3, 6, 19 and 38. The two moving allocations for the latter guide are the conjugate primes generated by \(1+2\zeta_8\) and its complex conjugate, above 17. All 32 qualifying words occur in the predicted rotated lines. Across the two guides, axis retention is eight out of eight and zero out of eight. This checks the line equations and energy calculations with the two generators supplied.

On the archived degree-64 nonprincipal ideal, there are two distinct Hermitian profiles at the certified minimum. For the written basis and the archived \(3/4\)-LLL basis, exact separating linear functionals exclude even a subfield-proportional guide for either profile from nonnegative combinations of 129 guides (columns, their half-turn averages, and a constant). For the \(99/100\)-LLL basis five columns give the first profile, enough for retention. The second still has a separating functional. This comparison used the archived minima after the fact. The replay verifies the inequalities over integers and the input hashes. [Finite certificate and replay](profile-ray-cone-replay/README.md)
