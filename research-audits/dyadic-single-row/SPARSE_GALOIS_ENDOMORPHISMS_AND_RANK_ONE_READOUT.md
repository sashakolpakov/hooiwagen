# Galois supports of integral endomorphisms and recovery of physical rank-one maps

Alexander Kolpakov

Let \(n\) be a power of two, \(K=\mathbb Q(\zeta_{2n})\), \(O=\mathbb Z[\zeta_{2n}]\), \(G=\operatorname{Gal}(K/\mathbb Q)\), \(\pi=1-\zeta_{2n}\). A unary marked Gram gives a fractional ideal \(I\) and an invariant positive metric \(q_\alpha(x)=\operatorname{av}_K(\alpha x\bar x)\) by rational linear algebra. Write \(\mu\) for its squared minimum and \(\beta\) for its written input length. The algorithmic quasipolynomial bounds below are bounded-error quantum \(2^{O(\log^2(2n))}\operatorname{poly}(\beta)\). We use the established complete unary list through \(5/2\) times squared determinant scale and its polynomial size on a normalized weakly stable unary lattice. [Complete unary ball](FROBENIUS_TRACE_AND_PROJECTIVE_SHORTEST_WORDS.md) · [Coefficient-list conventions and count](PARITY_ENDOMORPHISMS_FOR_THE_ORIGINAL_FIRST_MINIMUM.md#acquisition-of-the-two-coefficients)

On almost every canonical unitary class, every nonscalar integral endomorphism of bounded total nonidentity coefficient energy has more than \(n^{1/2-\varepsilon}\) Galois taps for each fixed \(\varepsilon>0\). At arbitrary support size there is nevertheless an input-only catalogue of all sufficiently short rank-one endomorphisms over a chosen subfield. Tests on the physical metric convert passing maps to sections containing a true first word.

## Separating the taps

Write \(T(x)=\sum_{\gamma\in S}b_\gamma\gamma x\) with actual nonzero support \(S\subseteq G\), \(h=|S|\), and \(T(I)\subseteq I\). For \(\sigma\in S\) put
\[
    D_\sigma=\prod_{\gamma\in S,\ \gamma\ne\sigma}(\sigma\zeta-\gamma\zeta),
    \qquad J_\sigma=I/(\sigma I),\qquad
    q_\sigma(b)=\operatorname{av}_K\!\left(\frac{\alpha}{\sigma\alpha}b\bar b\right).
\]
Then \(D_\sigma b_\sigma\in J_\sigma\). Apply the coefficients of \(\prod_{\gamma\ne\sigma}(Z-\gamma\zeta)\) to the \(h\) integral outputs on \(\zeta^j x\), \(0\le j<h\). Their sum is \(D_\sigma b_\sigma\,\sigma x\).

The coefficient projection is exactly \(D_\sigma^{-1}J_\sigma\) when other allowed coefficients can vanish. At odd primes \(D_\sigma\) is a unit and a pure tap supplies the projection. At the unique dyadic place conjugate the operator by a generator of the local ideal \(I\), reducing to \(I=O\). The divided difference \(L(x)=\sum_{\gamma\in S}\gamma x/D_\gamma\) takes every \(\zeta^j\) into \(O\). Its value vanishes for \(0\le j<h-1\), and thereafter equals the complete homogeneous symmetric polynomial of degree \(j-h+1\) in the nodes \(\gamma\zeta\), by partial fractions of \(\prod_\gamma(1-\gamma\zeta Z)^{-1}\). Local integer multiples give every allowed coefficient. Localization of the projected integer lattice proves the global equality.

Normalize \(v_\pi(\pi)=1\). At a fixed \(\sigma\zeta=\zeta^a\), the valuations \(v_\pi(\zeta^a-\zeta^b)=2^{v_2(a-b)}\) over the other odd exponent classes have sizes \(n,n/2,\ldots,2\) with multiplicities \(1,2,\ldots,n/2\). If \(h=2^k+r,\ 0\le r<2^k\), then
\[
       v_\pi D_\sigma\le n(k+r/2^k)\le n\log_2 h.                         \tag{1}
\]
The second inequality is the chord bound for the concave logarithm. The first is attained at a specified tap by choosing its closest nodes. For \(h=2^k\) a full congruence class of exponents attains it simultaneously at every tap.

The squared determinant scale of \(D_\sigma^{-1}J_\sigma\) in \(q_\sigma\) is \(g_\sigma=2^{-2v_\pi D_\sigma/n}\). Every nonzero coefficient has \(q_\sigma(b_\sigma)\ge g_\sigma\) by ideal integrality and AM–GM. The normalized physical Hilbert–Schmidt norm satisfies
\[
                 \|T\|_{\mathrm{HS}}^2/n=\sum_{\gamma\in S}q_\gamma(b_\gamma).       \tag{2}
\]
After splitting over the embeddings, the distinct Galois summands occupy disjoint permutations of the matrix entries. The ratio of output to input weights is \(\alpha/(\gamma\alpha)\).

Changing the temporary marked chart to \(zI,\alpha/(z\bar z)\) multiplies both \(b_\gamma\) and \(J_\gamma\) by \(z/\gamma z\). This preserves the support, every coefficient grade and the physical operator after transporting back.

## The growing-support obstruction on canonical unitary classes

Give \(\mathcal H=(1-\mathrm{conj})\mathrm{Cl}(K)\) the uniform measure on classes. Every member has a polynomial-height representative with \(I\bar I=O\) and integral unimodular canonical metric. Its size is \(n^{n/4}e^{O(n)}\). All but \(e^{-\Omega(n)}\) of these classes have canonical squared minimum \(\Omega(n)\). For every nonidentity \(\sigma\), the image of \(1-\sigma\) on \(\mathcal H\) has at least \(n^{n/8}e^{-O(n)}\) classes. Indeed \(\langle\sigma\rangle\) contains an involution, whose image is contained in that of \(1-\sigma\), and the established bound treats all three involutions. [Classes and their minima](../../IDEAL_CLASS_MINIMUM.md) · [Involution images and small ideals](../../SLOPE_IDEAL_DESCENT.md#a-lower-bound-on-the-asymmetric-cofactor)

For an automorphism of order \(q\ge\log_2 n\), the image has at least \(n^{n/4}e^{-O(n)}\) classes. A fixed upper class \(x\) satisfies \(x^q=\operatorname{ext}N x\) over \(F=K^\sigma\). Since the upper class number is odd, \(x\) is extended. The root discriminant of \(F\) is at most that of \(K\), which is \(n\). Minkowski's ideal bound and \(\zeta_F(2)\le\zeta(2)^{[F:\mathbb Q]}\) give \(h(F)\le(Cn)^{n/q}\), bounding the kernel by \(e^{O(n)}\). Every image class has equal-sized preimage. For \(X\le n^{n/2}\) the number of integral ideals of norm at most \(X\) is at most \(Xe^{O(n)}\) by the cited small-ideal estimate.

Suppose \(\sum_{\gamma\ne1}q_\gamma(b_\gamma)\le K_0\) for an absolute constant \(K_0\). This includes the parity test \(U=1+2T\) with rotation-averaged place bound three and \(t\in[-1,1]\). Completing the identity coefficient square gives \(4\sum_{\gamma\ne1}q_\gamma(b_\gamma)\le3+t^2\). Positive scalar-competitor terms have nonnegative mean and preserve this bound. A comparison verified solely on actual first words need not imply it. [Parity gate and scalar corrections](PARITY_ENDOMORPHISMS_FOR_THE_ORIGINAL_FIRST_MINIMUM.md)

For each nonidentity tap the integral ideal \(A_\sigma=(D_\sigma b_\sigma)/J_\sigma\) represents \(-(1-\sigma)[I]\) and satisfies
\[
              (NA_\sigma)^{1/n}
                   \le 2^{v_\pi D_\sigma/n}\sqrt{q_\sigma(b_\sigma)} .                \tag{3}
\]
When \(h\le16\lceil\log_2(2n)\rceil\), any nonidentity tap has right side \(O(\log(2n))\), and the exceptional fraction is at most \(n^{-n/8+o(n)}\) after trying all \(\sigma\). For larger \(h\), at most \(h/4\) nonidentity taps cost more than \(4K_0/h\). Since \(G\simeq C_2\times C_{n/2}\), at most \(h/4\) positions have order below \(h/8\). Some nonidentity tap therefore has grade at most \(4K_0/h\) and order at least \(h/8\). Its right side in (3) is at most \(2\sqrt{K_0h}\). If \(h\le n^{1/2-\varepsilon}\), its exceptional fraction is at most \(n^{-\varepsilon n/2}e^{O(n)}\). The union is over the at most \(n\) possible automorphisms. This permits the entire support to depend on the input. Under only an individual constant grade bound the same higher-order argument gives the threshold \(h\le n^{1/4-\varepsilon}\).

One can retain the actual valuations. Except on \(e^{-\Omega(n)}\) of the classes, every image class for every \(\sigma\) of order at least \(\log_2 n\) has least ideal norm at least \(c^n n^{n/4}\), for a sufficiently small absolute \(c>0\). Thus passing supports require
\[
       \sum_{\substack{\sigma\in S\\\operatorname{ord}(\sigma)\ge\log_2 n}}
               2^{-2v_\pi D_\sigma/n}\le K_0c^{-2}/\sqrt n .
\]
For example include each tap independently in an outer set with fixed probability \(0<\theta<3/4\). With probability \(1-o(1)\) this set contains **no passing nonscalar sub-support**, even after arbitrary deletions on the input. At each possible tap \(\sigma\), take the normalized valuations of its neighbors in the \(m\) closest dyadic shells for any \(0\le m\le\log_2 n\). Their random sum has expectation \(\theta m\). The squared range lengths of its independent summands sum to less than two by the shell multiplicities. Hoeffding and a union bound over all \(n(1+\log_2 n)\) choices bound every such sum by \(\theta m+O(\sqrt{\log n})\). For a subset of size \(h'\), take \(m=\lceil\log_2 h'\rceil\). Each remaining valuation divided by \(n\) is at most \(2^{-m}\), so all the remaining terms contribute at most one. Uniformly in every possible subset, \(v_\pi D_\sigma/n\le\theta\log_2 h'+O(\sqrt{\log n})\).

If \(h'\ge16\lceil\log_2(2n)\rceil\), a fixed fraction of the subset has order at least \(\log_2 n\). The class inequality now forces \(K_0\ge n^{1/2-o(1)}(h')^{1-2\theta}\). For \(\theta\le1/2\) this diverges directly. For \(1/2<\theta<3/4\) it is at least \(n^{3/2-2\theta-o(1)}\). All smaller nonscalar supports were already excluded simultaneously above. Both the source class and the outer set meet their high-probability events before the subset is chosen. A deliberately clustered outer set can behave differently.

The earlier artificial-symmetry proof separates two lower-field terms and gives a native-prime obstruction for the full-space trace certificate, including jumps of logarithmic relative degree. The present count uses individual tap ideals, high-order actions on unitary classes and a total coefficient budget for adaptive supports. [Artificial symmetries and the native trace obstruction](../../ARTIFICIAL_SYMMETRY_CUTS.md#what-a-lower-field-map-reveals-about-a-native-shortest-vector)

## Acquiring a rank-one map with any number of taps

Choose \(H\le G\), \(E=K^H\), \(h=|H|\ge2\), \(e=[E:\mathbb Q]\). The algorithm lists **every** nonzero \(E\)-linear integral endomorphism of \(E\)-rank one satisfying
\[
                         \|T\|_{\mathrm{HS}}^2/n\le\frac{5}{4h}.                      \tag{4}
\]
All subgroups can be tried using at most \(n^2\) generator pairs, since a subgroup of \(C_2\times C_{n/2}\) needs at most two generators. Rational fixed-field bases suffice.

The nondegenerate trace pairing gives \(T(x)=c\operatorname{Tr}_{K/E}(d x)\) with \(c,d\ne0\). Its taps \(b_\gamma=c\gamma(d)\), \(\gamma\in H\), are all nonzero. By (1), \(b_\gamma\in h^{-1}J_\gamma\), since \(h\) is dyadic and every \(D_\gamma\) is supported at \(\pi\). This coefficient ideal has squared determinant scale \(h^{-2}\). Acquire the complete unary lists on all \(h\) ideals through \(5/(2h^2)\) in their actual \(q_\gamma\) metrics. Every list has polynomial size. By (2), strictly more than half the true taps are listed. Half or more exceeding the threshold would already violate (4).

For each generator \(\sigma\) there is a position \(\kappa\) where both \(\kappa\) and \(\kappa\sigma\) are listed. Enumerate these positions and two nonzero list entries per generator, using different pairs when needed. Their ratios give
\[
                    \sigma(d)/d=\kappa^{-1}(b_{\kappa\sigma}/b_\kappa).
\]
Solve the simultaneous equations for \(d\) by rational linear algebra. A nonzero solution is unique up to \(E^\times\). Any selected coefficient then fixes \(c=b_\kappa/\kappa(d)\) and the scaling cancels out of \(T\). Rebuild its matrix, verify \(T(I)\subseteq I\) and (4), and remove duplicates. There are polynomially many trials of at most four list entries. Ideals and matrix entries have polynomial bit length. In particular an affordable coefficient has the known fractional-ideal denominator and physical archimedean bounds from its positive Gram. A rational kernel vector can be chosen by minors. All tests on rejected candidates have the same bit bound. Amplify the polynomially many unary calls jointly.

**A larger cutoff at small base degree.** Replace \(5/4\) in (4) by a rational \(1\le A<5/2\) and set \(\delta=(5/2-A)/(3/2)\). Every \(h^2q_\gamma(b_\gamma)\) is at least one. Hence the listed taps have density at least \(\delta\). Their pairwise differences generate a subgroup \(H_0\) of index at most \(1/\delta\), since these taps lie in a single \(H_0\)-coset. At most two of the actual differences generate \(H_0\), by taking a basis mod \(2H_0\). Enumerate these pairs of list entries and a nonzero listed anchor \(b_\kappa\), including the case \(H_0=1\). Solve the ratio equations on \(H_0\) for \(d_0\). Every solution is \(d=d_0 z\) with \(z\in F^\times\), \(F=K^{H_0}\). Discard branches with \([F:E]>1/\delta\). Write \(c_0=b_\kappa/\kappa(d_0)\). A true map factors as
\[
   I\ \xrightarrow{\ \operatorname{Tr}_{K/F}(d_0\cdot)\ }\ M
        \ \xrightarrow{\ R_z\ }\ N\ \xrightarrow{\ c_0\cdot\ }\ I,\qquad
   R_z(y)=\frac{\operatorname{Tr}_{F/E}(zy)}{\kappa(z)} .
\]
Here \(M=\operatorname{Tr}_{K/F}(d_0I)\) and \(N=(I/c_0)\cap F\) are full fractional \(O_F\)-ideals found by HNF. Compute the lattice of all \(O_E\)-linear maps \(M\to N\), of ordinary dimension \(b=e[F:E]^2\). The outside arrows realize this lattice injectively as integral endomorphisms of \(I\). Pull back their ordinary Hilbert–Schmidt metric by these same arrows.

Every nonzero map in this lattice has squared norm at least \(e\). Indeed unary \(I\) with any invariant metric is semistable as an ordinary lattice. Its first canonical destabilizing subspace would be invariant under multiplication by \(\zeta\), which acts irreducibly over \(\mathbb Q\). Comparing the covolume of the quotient by the saturated kernel with the integral image shows the product of nonzero singular values is at least one. Their squared sum is at least the ordinary rank, which is at least \(e\). The cap from (4) is now \(Ae\) in the ordinary Hilbert–Schmidt metric. Every residue class modulo four of the map lattice has at most one point through this cap since \(4>2\sqrt A\). Exact ordinary CVP in each class lists them all in \(2^{O(b)}\operatorname{poly}(\beta)\) bit time, including empty classes. Keep only actual integral \(E\)-rank-one maps meeting the original bound. If needed recover \(c,d\) by factoring a rank-one matrix over \(E\) and using the nonsingular trace pairing. This gives strict quasipolynomial time whenever \(e/\delta^2=O(\log^2(2n))\), with no condition on \(h\). Ideal charts, Hom lattices and induced metrics on every trial use only a fixed number of polynomial-height normal form computations.

**Source-class limitation at every support size.** All \(b_\sigma=c\sigma d\) have the same absolute norm. If \(\|T\|_{\mathrm{HS}}^2/n\le A/h\), then (2) and AM–GM give \(|N(hcd)|\le A^{n/2}\). For every \(\sigma\in H\), \((hb_\sigma)/J_\sigma\) is an integral ideal of this norm in the prescribed class. Any nontrivial \(H\) contains an involution. The preceding class count therefore excludes these rank-one maps on almost every canonical unitary class for fixed \(A\), for all \(h\) simultaneously. More intrinsically let \(C=(I/c)\cap E\), so \(\operatorname{Tr}_{K/E}(dI)\subseteq C\). One has \(O=O_E[\zeta]\) and the relative different is generated by the derivative of the minimal polynomial of \(\zeta\), namely \(D_1\) for the support \(H\). It contains \(hO\) by (1). For \(u\in dI\) we have \(\operatorname{Tr}_{K/E}(uO)\subseteq C\), whence \(u\in C\mathfrak D_{K/E}^{-1}\). Consequently
\[
                     (hcd)I\subseteq cC O\subseteq I,\qquad [I:cC O]\le A^{n/2}.
\]
This is an algebraic ideal inclusion. Descent of the metric is a separate condition.

## Pricing the physical sections

The eigenvalue on the image line is \(\lambda=\operatorname{Tr}_{K/E}(cd)\in O_E\) by integrality. Its squared coefficient grade is at most \(h\|T\|_{\mathrm{HS}}^2/n\) by the singular-value bound on each \(E\)-embedding. On \(O_E\subseteq O_K\) this grade is an integer. Under (4), \(\lambda=0\) or it is a signed power root. Thus \(T^2=0\) or \(P=T/\lambda\) is an integral projection. In the latter case test \(\|P\|_{\mathrm{op}}^2<4/3\) in the original Gram by an exact rational positive-definiteness test. It holds automatically for \(E=\mathbb Q,\mathbb Q(i)\) under (4), since there is one archimedean block up to conjugation and its only nonzero squared singular value is \(h\|T\|_{\mathrm{HS}}^2/n\).

For a passing projection the largest cosine between image and kernel is \(\sqrt{1-\|P\|_{\mathrm{op}}^{-2}}<1/2\). A shortest vector with both integral components nonzero would have grade strictly larger than half the sum of their grades, hence strictly larger than \(\mu\). For all such \(P_i\), every first word therefore belongs to one of their image lines or to the **single common kernel** \(\bigcap_i\ker P_i\). No commutation is required. Compute the saturated intersections with \(I\) and restrict the original Gram. If the image lines and common kernel have ordinary dimension \(O(\log^2(2n))\), exact ordinary SVP prices the whole first minimum in the stated time. Otherwise charge the respective section solves. All orthogonal rank-one projectors satisfy (4). [Original mixed-vector angle test](../../ARTIFICIAL_SYMMETRY_CUTS.md#when-several-cuts-certify-a-degree-reduction)

**Two lines in a standard relative power basis.** For any integral \(T\) define the real multiplier
\[
           C_T=\frac{1}{\alpha}\sum_\gamma
                          \gamma^{-1}(\alpha b_\gamma\bar b_\gamma).
\]
Character orthogonality on \(0\le j<n\) gives
\(\operatorname{av}_j q_\alpha(T\zeta^j w)=\operatorname{av}_K(\alpha w\bar w C_T)\).
Compare the place bounds by exact number-field arithmetic. Suppose \(E=\mathbb Q(\zeta^h)\) and the rank-one map satisfies \(C_T\le2/h\) everywhere. Expand \(dw=\sum_{i=0}^{h-1}u_i\zeta^i\) with \(u_i\in E\). If precisely \(k\) coefficients are nonzero, precisely a fraction \(k/h\) of the outputs \(c\operatorname{Tr}_{K/E}(d\zeta^j w)\) are nonzero. Each \(j\) reads one coefficient by the relative trace. For a shortest \(w\), if \(k\ge2\), those outputs cost at least \(\mu\) and their average over all rotations is at most \(2\mu/h\). Thus \(k=2\) and every live output attains \(\mu\). If \(k=1\) a rotation of \(w\) lies in \(d^{-1}E\). Hence **two physical lines**, \(cE\) and \(d^{-1}E\), suffice for one true first word. Price their saturated intersections with \(I\) in the actual metric. This proof includes nilpotent maps. More generally \(C_T\le k_0/h\) permits the image line and subsets of at most \(k_0-1\) occupied relative coordinates of \(dw\), for integral \(k_0\ge2\).

**Arbitrary base fields.** With any \(E\), set \(a_j=\operatorname{Tr}_{K/E}(d\zeta^j w)\) for \(0\le j<n\). Suppose the place multiplier is at most \(A/h\). If \(cE\) has no shortest word, every live output costs strictly more than \(\mu\). Thus fewer than \(Ae\) of the \(n\) readings are nonzero. Partition them into \(e\) consecutive blocks of \(h\) entries. One block has at most \(\lceil A\rceil-1\) live readings. Rotate \(w\) to bring the beginning of this block to index zero. The first \(h\) readings form an \(E\)-linear isomorphism \(K\to E^h\), since \(1,\zeta,\ldots,\zeta^{h-1}\) is an \(E\)-basis and the trace pairing is nondegenerate. Pull back all coordinate subspaces of dimension at most \(\lceil A\rceil-1\) under this known isomorphism. Together with \(cE\), these are actual minimum-bearing physical sections. This argument requires neither a guess of the rotating block nor a supplied trace-dual basis.

At \(A=2\) any base gives at most \(h+1\) image and trace-dual lines, and a standard base needs only the two earlier lines. For fixed \(A<5/2\) there are \(O(h^2)\) sections, each of ordinary dimension at most \(2e\). For \(e=O(\log^2(2n))\) the sole promise is existence of an integral rank-one map passing the place bound. Its mean makes it eligible for the larger-cutoff acquisition at the same \(A\). Test the computed maps and solve these sections by exact ordinary SVP. This gives a strict quasipolynomial original minimum, including every failed map trial. At variable \(A<5/2\) the same conclusion holds under the displayed \(e/\delta^2\) budget.

For a nonconstant example take a standard base, \(h\ge4\), \(I=B O\) for a fractional \(O_E\)-ideal \(B\), \(u=1+\zeta\), \(t=\zeta+\bar\zeta\), and \(\alpha=\beta_0|u|^2(1+t/20)\) with \(\beta_0\in E\) totally positive. The map \(T(x)=\operatorname{Tr}_{K/E}(ux)/h\) is integral by relative coefficient projection. For rank one the multiplier is \(C_T=(d\bar d/\alpha)\operatorname{Tr}_{K/E}(\alpha c\bar c)\). The relative mean of \((2+t)(1+t/20)\) is \(21/10\). Therefore \(h C_T=(21/10)/(1+t/20)\le7/3\), whereas its mean is at least \(21/10>2\) by Jensen. The \(A=7/3\) algorithm covers this map. Moreover \(\mu(I,\alpha)/g(I,\alpha)\ge(0.9/1.1)2^{-2/n}\mu(B,\beta_0)/g(B,\beta_0)\). Indeed \(uI\subseteq I\), the unperturbed relative blocks are orthogonal, and \(N(u)=2\). Choosing a high-minimum bottom ideal in growing degree \(e=O(\log^2 n)\) gives growing normalized parent minima. This family is also covered after arbitrary physical scalar transport.

**One coefficient pair gives a partial map at arbitrary base degree.** For fixed \(A<5/2\), take \(H^+=H\cap\langle5\rangle\), the subgroup that fixes \(i\). Its index \(l\) in \(H\) is at most two. Some \(H^+\)-coset has relative density at least \(\delta\) of listed taps. The differences of these positions generate \(H_0\le H^+\) with \(q'=[H^+:H_0]\le1/\delta\). Since \(H^+\) is a cyclic two-group, one actual difference generates \(H_0\). Enumerate a single pair of entries and their positions, allowing a repeated position and entry when \(H_0=1\). On the true branch it gives \(d_0,c_0,\kappa\) as above. The field \(F=K^{H_0}=\mathbb Q(\zeta^{|H_0|})\) is standard and \(q=[F:E]=l q'\le2/\delta\). On the selected coset the coefficients \(b_\gamma=c_0\gamma(d_0)\) are known exactly.

There is an integral operator using just that coset. For \(l=2\), form formally \(T_1=T+(\kappa i)^{-1}T\circ M_i\), where \(M_a\) means multiplication by \(a\). It retains \(\kappa H^+\) with factor two and kills the other coset. For \(l=1\) use \(T_1=T\). With \(\lambda=\zeta^{|H_0|}\), sum \((\kappa\lambda)^{-j}T_1\circ M_{\lambda^j}\) for \(0\le j<q'\). On \(\kappa H^+\), the ratios \(\gamma\lambda/(\kappa\lambda)\) are \(q'\)-th roots and equal one exactly on \(\kappa H_0\). Thus the result is the known operator
\[
      S(x)=q c_0\,\kappa\!\left(\operatorname{Tr}_{K/F}(d_0 x)\right),
      \qquad C_S\le q^2 C_T\le Aq/[K:F].
\]
The sums prove integrality even though the algorithm never acquires the full true \(T\). Compute \(S\) directly and verify its integrality and place bound on every branch. The output automorphism \(\kappa\) preserves nonzeroness and \(F\). The trace-reading argument gives its image line and sections with at most \(\lceil Aq\rceil-1\) occupied coordinates over \(F\). There are polynomially many sections for fixed \(A<5/2\). This also gives input-only physical sections at large \(e\), with their actual lower-rank solver cost still to be charged. At bounded base degree the full-map procedure gives the smaller ranks and section counts above. The finitely many small conductors can be handled directly.

## A physical three-tap example

Take \(n\ge32\), \(\eta=\zeta^{n/4}\) a primitive eighth root, \(\sigma\zeta=\eta\zeta\), \(\tau=\sigma^4\), \(E=K^\sigma\). Since \(\sigma\eta=\eta\), this is a cyclic relative extension of degree eight, with \(\tau\zeta=-\zeta\). Consider integral maps \(T=a+b\tau+c\sigma\) with all three coefficients nonzero and \(C_T\le1\) everywhere. The squared determinant scales of the three coefficient projections are \(g_1=g_\tau=2^{-5/2}\), \(g_\sigma=1/2\), by the pairwise valuations \(n,n/4,n/4\). Equation (2) gives \(\sum q_\gamma\le1\), and each \(q_\gamma\ge g_\gamma\). It follows that
\[
      \frac{q_\gamma(b_\gamma)}{g_\gamma}
               \le 1+\frac{1-\sum g_\rho}{\min g_\rho}
               =2\sqrt2-1<5/2 .
\]
Three complete unary lists and every triple test therefore acquire all these maps at quasipolynomial cost.

The kernel has \(E\)-rank at most two. For \(v=(x,\tau x)^t\), the kernel equation and its \(\tau\)-conjugate give \(\sigma v=Mv\) with a \(2\times2\) matrix over \(K\), since \(c,\tau c\ne0\). The solution space has dimension at most two over \(E\), even for singular \(M\). Indeed choose a maximal \(K\)-independent family of solutions. Their images under \(\sigma\) are independent, so comparison of coefficients in any further \(K\)-linear relation fixes those coefficients under \(\sigma\). A strict place in \(C_T\le1\) implies that every shortest orbit meets this kernel. At identical equality, if \(T\) is singular, either its kernel contains a shortest word or its image does, by the same rotation average. If \(T\) is nilpotent, the kernel alone contains a shortest word. Otherwise \(T\) would take the entire first shell into itself and no power could kill a nonzero member. Charge the actual ordinary or lower-field searches on retained sections.

An integral map with all three taps is the divided difference on \(\zeta,-\zeta,\eta\zeta\). Its values on the relative basis powers \(j=0,1\) vanish, and for \(2\le j<8\) they are \(\zeta^{j-2}h_{j-2}(1,-1,\eta)\), using the complete homogeneous polynomials. These coefficients have squared amplitudes \(1,1,2,2,1,1\) at every place by \(\sum h_sZ^s=((1-Z^2)(1-\eta Z))^{-1}\). The kernel is precisely the relative span of \(1,\zeta\). The map is strictly triangular and nilpotent. Each tap's squared modulus belongs to \(E\), and the average of the eight squared amplitudes, including the two zeros, is one. Thus \(C_T=1\) in the coefficient metric. The conclusions persist on \(I=zA O\) with \(\alpha=\beta_0/(z\bar z)\), \(A\) a lower ideal and \(\beta_0\in E\) totally positive, by conjugating the map by \(z\). The algorithm requires none of these hidden data. The elementary orthogonal example also has earlier solutions. The new acquisition includes all three-term maps satisfying the metric gate. The divided-difference example and the two-line coverage test were developed in the Socratic exchange with Trace.
