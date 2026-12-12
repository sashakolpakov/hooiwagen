# Exact SVP for hidden coefficient ideals of small index

Let \(n\ge2\) be a power of two, \(R=\mathbb Z[X]/(X^n+1)\) and \(q_0(f)=\sum_{i=0}^{n-1}f_i^2\). Write \(\mu(L)\) for the squared minimum and \(g(L)=(\det G)^{1/n}\) for a lattice with Gram matrix \(G\).

**Theorem.** Fix \(C>0\). Given a rank-one integral Gram matrix \(G\), its isometric scalar action \(J\), and an integer cap \(D\le\exp(C\log^2 n)\), one can recognize whether the input is \(R\)-linearly isometric to some integral ideal \(I\subseteq (R,q_0)\) of index \(m\le D\). On this class there is a deterministic classical algorithm that finds the exact minimum and all minimizing vectors in the original basis in \(n^{O_C(\log n)}\operatorname{poly}(\beta)\) bit operations, where \(\beta\) is the input bit length. The promise includes ideals with \(\mu/g=\Theta(\log n)\) that do not descend isometrically from the preceding dyadic conductor.

The earlier coefficient-block algorithm already gives quasipolynomial time and an unbounded ratio for related odd-syndrome ideals presented inside a known coefficient ring. Here the standard ambient lattice is recognized from a hidden basis, and the small-index bound suffices for every integral ideal once its ambient chart is recovered. [Earlier coefficient-block result](RAMIFIED_BLOCK_TRANSFER.md#the-remaining-large-quotient)

## Recovering the coefficient coordinates

An embedding as such an ideal gives a standard unimodular ambient lattice \(M\supseteq L\) of index \(m\), where \(L\) denotes the written input. Consequently \(\det G=m^2\). Check that the determinant is a square and that its integer square root is at most \(D\). For a fixed index bound one can use \(D=n^{A\lceil\log_2 n\rceil}\) with a fixed positive integer \(A\).

Integrality gives \(M\subseteq L^\#\). The discriminant group \(L^\#/L\) has \(\det G\) elements, represented in the input basis by \(G^{-1}z\bmod\mathbb Z^n\) for \(z\bmod G\mathbb Z^n\). Hermite normal form enumerates them in polynomial time per element. For each representative \(w\), compute the lattice
\[
              M_w=L+\sum_{i=0}^{n-1}\mathbb Z J^i w.
\]
Retain integral unimodular candidates. Test whether \(M_w\), with its Gram multiplied by \(n\), is isometric over \(R\) to the standard trace lattice. Lenstra and Silverberg's deterministic polynomial-time algorithm also returns the isometry. The trace Gram on the power basis of this ring is \(n\) times the identity. Thus a successful isometry provides an orthonormal coefficient basis of \(M_w\) and an explicit integral ideal as the image of \(L\). Every promised \(M\) occurs since \(M/L\simeq R/I\) is cyclic over \(R\). The preimage of \(1\bmod I\) gives a tested representative generating it. Exact basis changes, orbit powers and HNFs have polynomial bit lengths. The search costs \(m^2\operatorname{poly}(\beta)\). [Lenstra–Silverberg, Theorem 1.5](https://arxiv.org/pdf/1706.07373#page=3)

## Bounding the complete minimum search

In the recovered coordinates at most \(m\) classes are available modulo \(I\). If \(\binom nh>m\), two distinct binary words of weight \(h\) have the same class. Their difference is a nonzero ideal element of squared norm at most \(2h\). Under the index bound one may take \(h=\lceil(2C+2)\log n\rceil\) for all sufficiently large \(n\), since \(\binom nh\ge(n/h)^h\) and \(h\le\sqrt n\). Alternatively compute the least successful \(h\) by integer comparisons. Enumerate signed unit-coordinate sequences of length at most \(2h\) and test membership in \(I\). The argument \(\sum_i|v_i|\le\sum_i v_i^2\) includes every minimum in this search. Deduplicate the resulting vectors, minimize the original Gram exactly and convert the full minimum shell to the input basis. The count of tested sequences is at most \((2n+1)^{2h}\). At the finitely many small \(n\) where no \(h\) works, \(mR\subseteq I\) gives the cap \(m^2\), bounded in terms of \(C\) there.

## Hidden coefficient coordinates at fixed ring rank

At every fixed ring rank \(r\ge2\) there is a bounded-error quantum extension. Suppose the written lattice \(L\) embeds \(R\)-linearly and isometrically in coefficient \(R^r\) with index \(m\le\exp(C\log^2 n)\). From \(G,J\) alone one can recognize this condition and return every shortest vector in \(n^{O_{C,r}(\log n)}\operatorname{poly}(\beta)\) time.

Indeed \(\det G=m^2\), and the promised quotient \(R^r/L\) has at most \(r\) module generators. After checking the determinant, try all ordered \(r\)-tuples from \(L^\#/L\), form the ambient candidate by adjoining their scalar orbits, and retain integral unimodular candidates. This costs at most \(m^{2r}\) trials. In each candidate \(M\) list all words of squared length one using the fixed-rank Hermitian value algorithm at cap one. Its promise always holds here. In the dyadic power basis the normalized trace pairing on \(R\) is self-dual, so the integers \(\langle J^i x,x\rangle\) imply \(H(x,x)\in O_{K^+}\) for each \(x\in M\). The integral value ideal therefore has norm at least one. Amplify the quantum calls to keep total failure probability below \(1/3\). [Fixed-rank cap theorem](PROJECTOR_NORM_RECOVERY.md)

Distinct norm-one vectors in an integral lattice are orthogonal unless they agree up to sign. Each scalar orbit gives \(n\) orthogonal directions, since a positive scalar power below \(n\) cannot fix a nonzero vector up to sign. Check whether \(r\) disjoint signed orbits span all \(rn\) directions. Their unit Gram determinant and unimodularity give an orthonormal integral coefficient basis. Conversely, a coefficient \(R^r\) supplies all these orbits. Finally use the binary collision and signed-coordinate search above in dimension \(rn\). The recovered coordinates respect the action, and the conversion returns vectors in the original basis.

## A full-conductor family with growing minimum

For large dyadic \(n\), put \(k=\lfloor\log_2 n\rfloor\). Choose a prime \(p\equiv1\bmod 2n\) bounded by \(n^A\) for an absolute constant \(A\), and a root \(\omega\) of order \(2n\) in \(\mathbb F_p\). Linnik's theorem supplies such a prime for every sufficiently large \(n\). Trial division and scanning candidates for \(\omega\) both take polynomial time in \(n\) here. Set
\[
 I=\{f\in R: f(\omega^{2j-1})=0\bmod p,\ 1\le j\le k\}.
\]
The distinct split primes give \(m=[R:I]=p^k\) by CRT. Hence \(g=p^{2k/n}=1+o(1)\), and the small-index theorem applies. The odd-syndrome bound gives \(\mu\ge2k+1\) since every nonzero integral kernel word has Lee weight at least \(2k+1\). For a short proof, split the signed copies of a putative nonzero word of weight at most \(2k\) into a difference of two words of weight at most \(k\). Their odd power sums agree. For a signed-root multiset \(U\) of either word, the logarithm of \(\prod_{u\in U}(1+uT)/(1-uT)\) through degree \(2k\) depends only on these sums, since \(p>2k\). The ratios coincide by cross multiplication and the degree bound \(2k\). The factors in each ratio are coprime because opposite signs at a coordinate have been canceled. Their denominators recover the multisets, forcing equality of the words. The upper bound from the binary collision proves \(\mu/g=\Theta(\log n)\). [Linnik's theorem and its exponent](https://arxiv.org/abs/0906.2749) · [Odd-syndrome decoding proof](NEGACYCLIC_LEE_GRAPH.md)

The original \(R\)-lattice cannot be an isometric scalar extension from the preceding standard conductor when \(4k<n\). The coefficient trace pairing gives \(I^\#=\bar I^{-1}\). At the split prime \(p\), the nonzero local components of \(I^\#/I\) occur precisely at the root labels \(S\cup(-S)\), where \(S=\{1,3,\ldots,2k-1\}\) modulo \(2n\). The involution \(X\mapsto-X\) sends the label \(1\) to \(n+1\), outside this set. An extension with its induced trace metric admits the semilinear isometry fixing the lower-field module and applying this involution to scalars. It induces an automorphism of the discriminant group permuting the local components by that same involution, which the computed support excludes.

## Exact finite checks

In degree \(64\) take \(p=257,\ \omega=9,\ k=3\). The polynomial
\[
         -1-X-X^3-X^{12}+X^{39}+X^{50}-X^{59}
\]
vanishes at the three specified roots modulo \(257\). Its squared norm seven attains the lower bound. The exact determinant ratio is \(7/257^{3/32}=4.1607038975\ldots\). A separate degree-eight input uses \(p=17,\ k=1\) and an integral change of basis. Given only \(G,J\), the replay finds an orthonormal ambient orbit at the 22nd of 289 discriminant classes. The recovered coefficient chart and an independent rational ellipsoid enumeration agree on all 32 vectors of squared minimum three. The finite ambient recognition uses exact small-dimensional enumeration in place of the asymptotic Lenstra–Silverberg routine. [PARI/GP replay](../code/experiments/small_index_ideal_svp.gp)
