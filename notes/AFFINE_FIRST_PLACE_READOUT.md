# Reading a physical word from a first ternary residue

At squared cap \(B=3\mu/2\), a full first-place residue containing a minimum has at most 25 physical words, independently of dimension. If it has at least four, a single energy-weighted first moment reads the minimum. A positive semidefinite upper bound for the second moment has a separate use. When its large eigenspaces have small total dimension, a net in those directions and list decoding in the **original metric** recover the word. This lookup can use a sampled family without knowing the full residue of any word in it.

## The endpoint in a full residue

Let \(L\) be the original positive metric lattice with squared norm \(q\), minimum \(\mu>0\), and a lattice endomorphism \(\pi\) with \(q(\pi z)=3q(z)\) and \(3L\subseteq\pi L\). In the dyadic module setting take \(\pi=1+\sqrt{-2}\) in the eighth-root ring. Use Euclidean coordinates for the metric. Fix a minimum \(f\) and any set \(\mathcal F\) containing \(f\) inside \(f+\pi L\), with \(q(x)\le B\) for every member. All members must lie in the original lattice. The class is nonzero since \(q(f/\pi)=\mu/3\). It has exponent three and contains no antipodal pair. The two input lattices giving a choice that separates all minimizing words in their first residue are described in [Dyadic ternary singletons](DYADIC_TERNARY_SINGLETONS.md).

Write \(y_1,\ldots,y_k\) for the other distinct words. At \(B=3\mu/2\), the minimum separation in \(\pi L\) gives
\[
 \langle f,y_i\rangle\le-\mu/4,\qquad \langle y_i,y_j\rangle\le0\quad(i\ne j).
\]
Consequently \(k^2\mu^2/16\le|\langle f,\sum_i y_i\rangle|^2\le\mu\|\sum_i y_i\|^2\le\mu kB\), giving \(k\le24\).

For each distinct pair of other words, \(f+y_i+y_j\in\pi L\), and the same inner-product bounds give \(q(f+y_i+y_j)\le3\mu\). Either the sum is zero or equality holds in **all** the bounds, including \(q(y_i)=q(y_j)=B\). If \(k\ge3\), for each \(i\) at most one \(j\) makes the sum zero. Hence every \(y_i\) has energy \(B\) and \(\langle f,y_i\rangle=-\mu/4\). Now \(q(-f-y_i)=2\mu>B\), so all pair sums are nonzero and all distinct \(y_i,y_j\) are orthogonal. Both \((y_i-y_j)/\pi\) and \((f+y_i+y_j)/\pi\) are original minimum words. For \(k=2\), either the same endpoint equalities hold or \(f+y_1+y_2=0\). For \(B<3\mu/2\), every such triple must sum to zero, so \(k\le2\).

On the branch with at least four words, a transfer pricing one weighted measurement can use
\[
 \sum_{x\in\mathcal F}(B-q(x))x=(B-\mu)f,\qquad
 \sum_{x\in\mathcal F}(B-q(x))xx^{\mathsf T}=(B-\mu)ff^{\mathsf T}.
\]
The measurement must enforce the original physical conditions. Projected records or repeated copies with unknown multiplicities change the identities.

## Lookup from an upper Gram

Suppose a deterministic or sampled trial supplies an input-computable positive semidefinite \(U\) with
\[
                   U\succeq\sum_{x\in\mathcal F}xx^{\mathsf T}.
\]
For this operation \(\mathcal F\) can be any family of affordable original words. Extra terms from a relaxation may enter the majorant. The 25-word bound applies to physical words in one full residue containing a minimum; extra terms have their own spectral cost. For a rational coordinate metric \(G\) and a majorant \(U_0\) on coefficient outer products, use \(U=G^{1/2}U_0G^{1/2}\).

Take a guaranteed decoding radius \(\rho>0\) for \(L\) in its original metric. For the fixed-module-rank theorem use a certified lower bound on \(\operatorname{nd}_{\min}(L)/\gamma\), with fixed \(\gamma>1\). At a **named** class \(c+\pi L\) one may instead subtract its representative and decode in \(\pi L\), with radius larger by \(\sqrt3\). At an **unnamed** class or a family spanning unknown residues, decode in \(L\) itself. Verify list outputs in the original lattice and metric. [Published list-decoding radius and scope](PUBLISHED_BOUNDARY.md)

For the orthogonal projector \(P_d\) on the top \(d\) axes of \(U\), every \(x\in\mathcal F\) satisfies
\[
                     \|(1-P_d)x\|^2\le\lambda_{d+1}(U).
\]
Indeed \(xx^{\mathsf T}\preceq U\); test the inequality in the normalized tail direction when nonzero. Set \(\lambda_{D+1}=0\) in physical dimension \(D\). When \(\lambda_{d+1}(U)\le\rho^2/16\), grid the top \(d\) coordinates over \([-\sqrt B,\sqrt B]\) at spacing \(\rho/(2\sqrt d)\), padding one endpoint step if needed. The rounding error and tail are each at most \(\rho/4\). At most
\[
                         (3+4\sqrt{dB}/\rho)^d
\]
list calls cover the family. For \(d=0\) use the origin alone. A call in \(L\) can also return a shorter verified word from elsewhere. This gives a search cost. Sampling uniformly from the resulting list would require accounting for duplicate outputs.

Rational inputs admit polynomial-bit centers. The spectrum equals that of the rational matrix \(U_0G\), self-adjoint in \(G\). Isolate its distinct eigenvalues using its characteristic polynomial after clearing denominators; their separation requires polynomially many bits. Approximate orthonormal eigenspace bases to spend at most \(\rho/16\) on locating the net centers in physical norm and another \(\rho/16\) on rounding them back to rational input coordinates. These errors fit inside the stated grid margin. A repeated eigenspace at or below the tail threshold can be omitted in its entirety. The costs include computing the majorant, obtaining a certified radius, linear algebra and all list calls.

Suppose a sampled trial has probability \(\sigma\) of containing a minimum and passing the spectral test for some \(d\le d_0\). Select \(d\) from the measured spectrum on each trial, discard trials exceeding the cap, and keep the shortest verified word across repetitions. With accurate list calls the failure probability after \(m\) independent trials is at most \((1-\sigma)^m\). Allocate additional decoder error across the calls attempted. The sampler, inverse \(\sigma\), net size and decoder must each be priced. There is no general supplier or success bound here.

## Accuracy needed at the endpoint

Let \(C=\sum_{x\in\mathcal F}xx^{\mathsf T}\) in a correct full class at the endpoint. Every **positive** eigenvalue of \(C\) is at least \(\mu/40\). In the rigid case put \(u=f/\sqrt B\) and let \(P\) project onto the span of the orthogonal \(y_i\). Then
\[
 C/B=P+uu^{\mathsf T},\qquad \|u\|^2=2/3,\qquad\|Pu\|^2=k/36.
\]
The two exceptional eigenvalues (adjoining a zero when \(k=24\)) are roots of
\[
                  z^2-(5/3)z+(24-k)/36=0.
\]
This follows by restricting to the span of \(Pu\) and \((1-P)u\). The other eigenvalues are 0 or 1 in these units. For \(k\le23\) the smaller root is at least \(1/60\); for \(k=24\) only the positive spike and eigenvalues 1 are relevant. For \(k=0\) use \(C=ff^{\mathsf T}\). For \(k=1\), \(y=y_1\) satisfies \(q(f+y)\ge\mu\) and \(\langle f,y\rangle<0\), hence \(|\langle f,y\rangle|\le q(y)/2\). The two-vector Gram determinant is at least \(5\mu^2/8\) and its trace at most \(5\mu/2\), giving smaller eigenvalue at least \(\mu/4\). In a nonrigid three-word family \(f+y_1+y_2=0\). Adding \(y_2y_2^{\mathsf T}\) on the two-dimensional span of \(f,y_1\) preserves this lower bound.

For \(r=\operatorname{rank}C\le25\), suppose \(U=C+E\) and \(0\preceq E\preceq\epsilon I\). Then \(\|(1-P_r)U\|\le\epsilon\) by the variational eigenvalue bound, so \(\|(1-P_r)C\|\le2\epsilon\). Write \(f=Cz\) with \(\|z\|\le40/\sqrt\mu\) by the positive eigenvalue bound. Thus \(\|(1-P_r)f\|\le80\epsilon/\sqrt\mu\). The grid works for \(f\) already at \(\epsilon\le\rho\sqrt\mu/320\). One can try all \(r\le25\), or use the top 25 axes if available. In the rigid case \(\operatorname{tr}C=\mu+kB\). For the true \(k\), the excess of \(\operatorname{tr}U\) over that value bounds \(\|E\|\). Trying \(k=3,\ldots,24\) takes a constant number of trials. A trace excess at a wrong \(k\) does not certify accuracy.

There is also a four-center lookup in the rigid case. For \(3\le k<24\), let \(g_+>1>g_->0\) be the exceptional roots above, with unit eigenvectors \(v_+,v_-\). The squared coordinates of \(u\) along these axes are
\[
 |\langle u,v_+\rangle|^2=\frac{g_+(g_+-1)}{g_+-g_-},\qquad
 |\langle u,v_-\rangle|^2=\frac{g_-(1-g_-)}{g_+-g_-}.
\]
These solve the trace and rank-one determinant identities for \(C/B-uu^{\mathsf T}=P\) on the exceptional plane. Try four choices of signs and multiply by \(\sqrt B\). For \(k=24\) use the top direction alone with length \(\sqrt\mu\). For each of the finitely many \(k=3,\ldots,23\), both spike eigenvalues are separated by absolute constants from each other and from 0 and 1. At sufficiently small \(\epsilon/B\), their corresponding unit eigenvectors in \(U/B\) differ, up to sign, by \(O(\epsilon/B)\). Projecting each perturbed eigenvector equation onto the other exact eigenspaces bounds the off-axis norm by the residual divided by the gap. Using the coefficients from the tried \(k\), one center is within \(O(\epsilon/\sqrt\mu)\) of \(f\).

## Reading a bounded list from parity

Take an injective \(m\)-bit encoding of the physical words and a cardinality bound \(K\) for the trial family. Suppose its parity can be priced after fixing any at most \(\lfloor\log_2 K\rfloor+1\) literal bits, including the original physical conditions and the trial predicate. For any nonempty residual set of at most \(K\) words, some singleton can be specified with at most \(\lfloor\log_2 K\rfloor\) pins. Whenever more than one word remains, take any bit on which two differ and retain the smaller nonempty side. The number left is at most half the previous number. Enumerating the pin patterns takes \((2m)^{O(1+\log K)}\) trials without receiving a distinguishing bit or a subset count.

For every pattern of odd parity, query parity with each additional bit fixed to one. These readings give the bitwise XOR of the residual words and recover the word itself on a singleton. With a verifier for trial-family membership, remove each confirmed, previously unlisted word by subtracting its indicator from subsequent parity queries. Repeat at most \(K\) times. This lists the family, including any minimum in it. A designated word can require more than a minority path; deletion accounts for this case. At \(K=25\), four pins plus one marked bit suffice. When the size bound is conditional, cap work on all trials and verify every output. Without a separate membership test one can instead enumerate at most \(K-1\) pins: each designated word differs from every other family member on some bit. Then original physical verification alone suffices to recover a minimum among candidates when the size and coverage conditions hold, at cost \((2m)^{O(K)}\) parity queries.

## Cap overshoot

For \(B=(3/2+\eta)\mu\) with \(\eta\ge0\), the same Cauchy argument yields
\[
 k\le\frac{3/2}{(1/4-\eta/2)^2-\eta}
 \qquad\left(0\le\eta<(5-2\sqrt6)/2\right).
\]
Indeed pairwise inner products of other words are at most \(\eta\mu\), and \(\langle f,y_i\rangle\le-(1/4-\eta/2)\mu\). For \(k\ge3\), each \(i\) admits a \(j\) with nonzero \(f+y_i+y_j\). Put \(d_i=(B-q(y_i))/\mu\). Expansion gives
\[
 3\mu\le q(f+y_i+y_j)\le\mu[3+6\eta-3(d_i+d_j)].
\]
Hence \(d_i\le2\eta\) for every competitor. The weighted first moment divided by \(B-\mu\) lies within \(2k\eta\sqrt B/(1/2+\eta)\) of \(f\). If a trial uses \(\mu_0=2B/3\), replacing the divisor by \(B-\mu_0=B/3\) costs another \(O(\eta\sqrt B)\) in this bounded-list regime for \(\eta\) in a fixed sufficiently small interval. A sufficiently fine cap mesh can fit the error inside the guaranteed decoding radius. Its size and the price of all measurements and attempts remain part of the cost.
