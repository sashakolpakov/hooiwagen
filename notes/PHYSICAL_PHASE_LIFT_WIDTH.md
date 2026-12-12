# Physical bilinear phases on a conductor block

Let \(n\) be a power of two and \(\omega\) of order \(2n\) modulo an odd prime \(p\). Write \(\sigma(y)=\sum_i y_i\omega^i\bmod p\). In a [half-ball Fourier response](QUADRATIC_PHASE_ALLOCATION_TEST.md) the physical interaction for one multiplier \(t\ne0\) is \(e_p(t\sigma(y)\sigma(u))\). Consider a direct contraction that represents its phase in physical coordinates as a bounded real bilinear form of small rank, allowing integer period shifts at every entry. The following estimate applies before summing the auxiliary word \(u\).

## Product of the nonzero singular values

Take blocks of size \(m\mid n\), each consisting of one index class modulo \(n/m\). Put \(\theta=\omega^{n/m}\) and \(h=(1,\theta,\ldots,\theta^{m-1})^T\bmod p\). On any two complete blocks the required physical matrix has entries \(a h_i h_j/p\bmod 1\) for fixed \(a\ne0\bmod p\). Let \(D\) be **any** integer matrix with \(D\equiv a h h^T\bmod p\), including arbitrary multiples of \(p\) added separately at its entries. Write \(s=\operatorname{rank}_{\mathbb Q}D\). The nonzero singular values \(\lambda_1\ge\cdots\ge\lambda_s>0\) of \(D/p\) satisfy

\[
                  \prod_{j=1}^s \lambda_j\ \ge\ p^{1-2s/m}.             \tag{1}
\]

Set \(\Lambda=p\mathbb Z^m+\mathbb Z h\), with any integral lift of \(h\). Its covolume is \(p^{m-1}\). Every rank-\(b\) sublattice of \(\Lambda\) has covolume at least \(p^{b(1-1/m)}\). Indeed the signed cyclic shift leaves \(\Lambda\) invariant and is rationally irreducible since its minimal polynomial is \(X^m+1\). Among sublattices minimizing the determinant to the reciprocal of their rank, take a primitive one of largest rank. Such a minimum exists by discreteness of the exterior lattices. Its sum with any signed shift of itself again minimizes after saturation. This follows by applying
\(\det(L_1\cap L_2)\det(L_1+L_2)\le\det(L_1)\det(L_2)\), with the determinant in dimension zero equal to one. For primitive rational subspaces the inequality follows by projecting orthogonally off their intersection and bounding the volume of the concatenated bases there. Maximality and irreducibility make the minimizing subspace full.

Let \(U,V\) be basis matrices for the primitive column and row lattices of \(D\), obtained by intersecting their rational spaces with \(\mathbb Z^m\). Each basis has rank \(s\) modulo \(p\), and each image contains \(h\bmod p\) because a column or row of \(D\) is a nonzero multiple there. Thus \([U\mathbb Z^s:U\mathbb Z^s\cap\Lambda]=p^{s-1}\). Applying the sublattice bound gives \(\operatorname{vol}(U)\ge p^{1-s/m}\), and likewise for \(V\). Write \(D=U S V^T\) with \(S\) integral since both basis inclusions admit integer left inverses. The reduction of \(S\) has rank one, so \(p^{s-1}\mid\det S\). The product of nonzero singular values of \(D\) is \(\operatorname{vol}(U)|\det S|\operatorname{vol}(V)\). Dividing by \(p^s\) proves (1).

## Approximation threshold

Take \(L\ge1\) with \(\|D/p\|_{\rm op}\le L\), and \(0\le r<m\). If \(L^r<p^{1-2r/m}\), then \(s>r\). Every rank-\(r\) approximation in operator norm has error at least

\[
                 \lambda_{r+1}\ \ge\ (p L^r)^{-1/(m-r)}.               \tag{2}
\]

Indeed (1) gives \((s-r)\log\lambda_{r+1}\ge(1-2s/m)\log p-r\log L\). After division by \(s-r\) the right side is \(-2\log p/m+[(1-2r/m)\log p-r\log L]/(s-r)\). The bracket is positive, so \(s=m\) gives the weakest bound. For \(\log p=\Theta(n)\), \(m=n\), and polylogarithmic \(r,\log L\), the lower bound stays separated from zero. The norm in (2) measures the phase lift before exponentiation. Restricting the physical source or summing the auxiliary digits can change the cost of contraction.

## Sparse exceptional interactions and dyadic phases

Suppose up to \(E\) arbitrary bipartite physical interactions are charged separately. Choose \(d\mid n\) with \(d^2>E\). Among the \(d^2\) ordered pairs of index classes modulo \(d\), at least one complete block pair contains no exceptional interaction. Apply (1) and (2) there with \(m=n/d\), since restricting to a block cannot increase a global approximation rank or operator-norm error. A graph on \(2n\) sites with treewidth \(w\) has at most \(2nw\) edges by degeneracy. For sublinear \(w\ge1\) this leaves a block of size of order \(\sqrt{n/w}\).

A rational background \(C/Q\) with positive integer denominator \(Q\) coprime to \(p\) may also be subtracted at every edge. The remainder on the unexceptional block is \(D/(pQ)\) with \(D\bmod p=Qa h h^T\). Apply (1) and (2) to \(D/p\) with its scaled norm bound and divide the resulting singular-value bound by \(Q\). This includes interactions already priced by binary Clifford phases with fixed denominator. A small exact rank \(r\) and \(m\ge4r\) would require \(p\le (Q L_0)^{2r}\) for \(L_0\ge1\) bounding the remainder norm. In that regime the direct prime table has quasipolynomial size whenever \(r,\log(Q L_0)\) are polylogarithmic.

## Rectangles in a tree cut

For arbitrary subsets \(I,J\) of the two size-\(m\) blocks, the same argument gives

\[
 \prod_{j=1}^s \lambda_j\ \ge\
             p^{(|I|+|J|-2s)/m-1},                                    \tag{3}
\]

where \(D\) is now the integer lift on \(I\times J\) and the \(\lambda_j\) are the singular values of \(D/p\). To see this, enlarge the primitive column saturation by all standard basis vectors off \(I\). This orthogonal extension has dimension \(s+m-|I|\), unchanged covolume, and contains \(h\) modulo \(p\). The full-lattice argument bounds its covolume below by \(p^{(|I|-s)/m}\). The row argument supplies \(p^{(|J|-s)/m}\). The remaining integer middle factor again has determinant divisible by \(p^{s-1}\).

In particular any phase tensor cut separating most of one register from most of the other has an exact rank obstruction as soon as \(|I|+|J|\ge(1+\delta)m\) with fixed \(\delta>0\), \(\log p=\Theta(m)\), and \(r,\log L\) polylogarithmic. This concerns a low-rank lift of the bilinear interaction across that cut. A site-interleaved cut can have \(|I|+|J|=m\) for both crossing rectangles, and then the positive exponent in that argument disappears. The [physical cut-rank contraction](PHYSICAL_PHASE_CUT_RANK.md) allows such trees.

## A prime-counting bound for every physical ordering

For a single large prime the balanced case of (3) can lose its positive exponent. The following uniform count also handles those cuts. Let \(p\in[P,2P]\) with \(\log P=\Theta(n)\). Fix an operator norm cap \(L\ge1\), a bound \(nw\) on the number of exceptional edges on one physical register and one auxiliary register, and
\[
 T=\log(2n)+\log(2L)+w,\qquad R=\lfloor n/T^2\rfloor,\qquad k=4R .
\]
Assume \(T\) is polylogarithmic. Apart from at most \(P^{3/4+o(1)}\) primes, for every \(\omega\) of order \(2n\), every \(t\ne0\), and every pair \(I,J\) of at least \(k\) sites each, every integer lift \(D\equiv t h_I h_J^T\bmod p\) of norm \(\|D/p\|_{\rm op}\le L\) has rank greater than \(R\). Here \(h_i=\omega^i\) over the entire original register.

Indeed, if \(s=\operatorname{rank}(D)\le R\), its two primitive saturations and integer middle factor give
\(\operatorname{vol}(U)\operatorname{vol}(V)\le pL^s\). Use the side of smaller covolume, called \(U\). There exist \(s\) independent integer vectors in its lattice whose lengths have product at most \((C\sqrt{s})^s\operatorname{vol}(U)\), by the Euclidean-ball form of Minkowski's second theorem. Independence suffices since only their rational span is used. [Minkowski's second theorem, MIT lecture notes](https://people.csail.mit.edu/vinodv/COURSES/CSC2414-F11/L2.pdf)

Set \(H=\lceil P^{3/(4k)}\rceil\). On any \(k\) actual sites of that side allow digits \(0,\ldots,H\). The tuple of integer inner products with the independent vectors takes at most
\[
 (2kH+1)^s(C\sqrt{s})^s\operatorname{vol}(U)
       \le P^{3/16+1/2+o(1)}
\]
distinct values. Each vector has length at least one, and \(\log L\) times \(R\), as well as \(R\log n\), is \(o(n)\). There are at least \(P^{3/4}\) digit choices. Their difference at a collision gives a nonzero \(c\in\mathbb Z^n\), supported on at most \(k\) sites with \(\|c\|_\infty\le H\), such that \(\sum c_i\omega^i=0\bmod p\). This follows because the corresponding restriction of \(h\bmod p\) belongs to the saturation modulo \(p\) and \(c\) annihilates its entire rational column space.

There are at most \(n^k(2H+1)^k=P^{3/4+o(1)}\) such coefficient choices. For each, \(c(\zeta_{2n})\) is nonzero because \(X^n+1\) is irreducible. Its integer norm has magnitude at most \((kH)^n\). Every admissible prime for this choice divides the norm, so only polynomially many primes in the interval are charged per choice. This proves the exceptional-set count simultaneously for all site selections and lifts.

Two consequences also hold outside this exceptional set.

* With any polylogarithmic \(r\), the error of a rank-\(r\) real approximation to a bounded lift on this rectangle is at least \((pL^r)^{-1/(R-r)}=\exp(-O(T^2))\) for large \(n\). Indeed the primitive volumes in the factorization are at least one, so the product of the \(s>R\) nonzero singular values of \(D/p\) is at least \(1/p\). The largest \(r\) have product at most \(L^r\).
* Any binary tree on the literal sites of the physical and auxiliary registers has a cut with a physical-to-auxiliary rectangle of at least \(n/3\) sites on each side, up to integer rounding. Suppress all other leaves. An edge of the induced subcubic tree has between \(2n/3\) and \(4n/3\) of its \(2n\) leaves on each side, as seen by walking toward a component larger than \(4n/3\). On this cut one of the two orientations separates at least \(n/3\) physical sites from at least \(n/3\) auxiliary sites. This induced split occurs on the original tree. In that rectangle take \(k\) rows of smallest exceptional degree. They remove \(O(kw)=o(n)\) columns, leaving a clean \(k\)-by-\(k\) rectangle. Hence the lower bound applies to every proposed order, even after these exceptional interactions are handled separately. With a common background denominator \(Q\) coprime to \(p\), use \(QL\) in the theorem for a remainder capped by \(L\), then divide the error floor by \(Q\).

This obstruction concerns direct real low-rank approximations of lifted cross phases. A polynomial tensor identity on the restricted physical paths, a low rank after summing the auxiliary words, or a method with a controlled signed error after cancellation has different hypotheses.

## A single mask on a sign sector

Fix positive magnitudes \(w_i\) on \(s\ge1\) sites of squared energy \(B\le\mu(\ker\sigma)\). Use all \(2^s\) complete physical sign assignments. Choose any occupied pivot. Let \(U_w\) run over all signs on the other \(s-1\) sites at the same magnitudes, with zero at the pivot. Its \(N=2^{s-1}\) prime residues are distinct. An equality would give the nonzero native word \((u-u')/2\) of energy at most \(B-w_{\rm pivot}^2<B\), since 2 is invertible modulo \(p\).

Consequently the Fourier mask \(N^{-1}\sum_{u\in U_w} e_p(t\sigma(y)\sigma(u))\) has mean squared response exactly \(1/N\) on each foreign sign word and response one on a native word. A single random dilation has expected total foreign squared weight at most two across the entire sector. Two independent dilations give at most \(2^{2-s}\). For a supplied word each mask is a product of ordinary cosines at the nonpivot sites. Acquiring sectors that cover a true magnitude pattern, and contracting the sign sum on an occupied sector, both require accounting.

An occupied sector contains precisely one antipodal pair \(f,-f\). Any two signs agreeing at the pivot with equal prime residues would yield the forbidden strict-subminimum half-difference. With two masks and \(s\ge6\), the total foreign weight is below \(1/2\) with probability at least \(7/8\), by the displayed expectation and Markov. On this event the DC weight is within \(1/2\) of 2 on an occupied sector and within \(1/2\) of zero on an empty one. For each \(i\), the root sum with the additional sign \(\operatorname{sgn}(y_i y_{\rm pivot})\) is within \(1/2\) of \(2\operatorname{sgn}(f_i f_{\rm pivot})\) on an occupied sector. Thus \(s\) unnormalized DC and pair-sign measurements to absolute error \(1/4\) recover and verify the word up to global sign, without any physical prefix query. Smaller sectors can be enumerated directly. Computing these joint measurements still requires a contraction on the same physical word and the same two dilations.
