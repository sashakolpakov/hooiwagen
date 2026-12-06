This is the current mathematical proof attempt for the critical primitive-coset
step. The universal quasipolynomial quantum exact-SVP theorem remains unproved.
The reductions below have mathematical proofs; the promised quantum decoder
specified at the end has no implementation or complexity proof yet. The
later binary normalization and odd-dual certificate algebra have separate
Lean proofs; the full decoder reduction in this draft is mathematical prose.

The [geometric isolation argument](GEOMETRIC_ISOLATION.md) now reduces
this decoder to a specific normalized Gaussian first moment. Its random
displacement gives an inverse-polynomial objective gap uniformly over
the original class, including multiple minimizing orbits. The analytic
and deterministic reduction has a mathematical proof, with its algebra
partly formalized. The quasipolynomial cost of moment evaluation remains
unproved.

Let \(n=2^k\), \(D=rn\), and let \(L\) be a torsion-free rank-\(r\)
\(\mathbb Z[\zeta_{2n}]\)-module, presented as \(\mathbb Z^D\), with integral
positive definite energy \(q(x)=x^{\mathsf T}Gx\). Write \(J\) for multiplication
by \(\zeta_{2n}\), so \(J^n=-I\) and \(J^{\mathsf T}GJ=G\). Put
\(\Pi=I-J\), and choose representatives \(\delta_a\) for
\(L/\Pi L\cong\mathbb F_2^r\), with \(\delta_0=0\).

**The special target.** Fix \(j\ge0\) and a nonzero class \(a\). We seek

\[
\min_{z\in L}E_{j,a}(z),\qquad
E_{j,a}(z)=q\bigl(\Pi^j(\delta_a+\Pi z)\bigr).
\tag{1}
\]

For \(0\le j<n\), the
[binary ramified generator](BINARY_RAMIFIED_NORMALIZATION.md)
\(a_j=\prod_{b:\operatorname{bit}_b(j)=1}(1-\zeta^{2^b})\) satisfies
\(a_j=\pi^ju_j\) for a unit \(u_j\equiv1\pmod\pi\).
Consequently the affine point set in (1) is exactly
\(a_j(\delta_a+\Pi L)\). The substituted metric obeys
\(n^{-2\log_2n}q\le q\circ a_j\le n^2q\), independently of the
module class and input basis. This controls an additional source of
anisotropy without constructing the missing optimizer.

The [odd-dual certificate route](ODD_DUAL_CERTIFICATES.md) supplies exact
lower bounds for these same cosets. Its bounded search now succeeds on
all layers of the norm-97 example. The
[nonfree trace calculation](ODD_DUAL_BOUNDARY.md) requires rounding in
the affine energy residue class, rather than only by the content of
the homogeneous form. A deformation of that example disproves
completeness of the single quadratic certificate cone even with affine
rounding. Uniform primitive recovery remains unconstructed.

Put \(S=I+J+\cdots+J^{n-1}\). Since \(\Pi S=S\Pi=2I\), the rational
point \(c_a=-\Pi^{-1}\delta_a=-S\delta_a/2\) satisfies

\[
2c_a\in L,\qquad c_a\notin L,\qquad Jc_a-c_a=\delta_a\in L.
\tag{2}
\]

Thus \(c_a+L\) has exact order two and is fixed by \(J\) on the torus
\((L\otimes\mathbb R)/L\). Completing the square introduces no approximation:

\[
H_j=(\Pi^{j+1})^{\mathsf T}G\Pi^{j+1},\qquad
E_{j,a}(z)=(z-c_a)^{\mathsf T}H_j(z-c_a).
\tag{3}
\]

Moreover the explicitly computable affine map
\(A_a(z)=Jz-\delta_a\) preserves \(L\), fixes \(c_a\) in the real vector
space, and preserves (3). Its action on \(L\) is free of period \(2n\).
Indeed \(A_a^b(z)-c_a=J^b(z-c_a)\); for \(0<b<2n\), \(J^b-I\) is
invertible over \(\mathbb Q\), since all eigenvalues of \(J\) are primitive
\(2n\)-th roots. A fixed point would therefore be \(z=c_a\notin L\).
Consequently even a rank-one instance has at least \(2n\) minimizing points.
Any quantum hidden-shift argument must accommodate this orbit and cannot
assume a unique minimizing point. More than one minimizing orbit can occur.

**A sufficient promised decoder.** For a positive integral invariant energy
\(Q\) on \(L\), a nonzero \(a\in L/\Pi L\), and an integer \(B\ge1\),
consider the following task:

\[
\begin{gathered}
\text{promise:}\quad \forall\,0\ne y\in\Pi L,\quad Q(y)>B;\\
\text{if }\exists x\in\delta_a+\Pi L\text{ with }Q(x)\le B,
\text{ return such an }x\text{ with probability at least }2/3.
\end{gathered}
\tag{4}
\]

On other inputs the algorithm may return any vector or fail. Every returned
vector is checked for coset membership and exact energy before being used.
No certificate of emptiness is required. For fixed \(r\), the proposed
decoder must have uniform time \(\exp((\log(s+2))^{O_r(1)})\), where \(s\)
is the full binary length of its input. This bound includes its state
preparation and every oracle implementation.

**Reduction from exact SVP to (4).** Choose the energy \(U\) of any nonzero
input basis vector, so the squared minimum is at most \(U\). Let

\[
h=1+\lfloor\log_4 U\rfloor,\qquad N=nh,\qquad L_j=\Pi^jL.
\tag{5}
\]

The ramification identity \(\Pi^nL=2L\) gives
\(L_N=2^hL\). Because the nonzero energies on \(L\) are positive integers,
every nonzero vector of \(L_N\) has energy at least \(4^h>U\).

For any threshold \(1\le B\le U\), run (4) for every \(0\le j<N\) and
every \(a\ne0\), using the energy \(Q_j=q\circ\Pi^j\). Return any verified
vector \(\Pi^jx\) whose energy is at most \(B\).

If the original lattice has no nonzero vector of energy at most \(B\), no
verified output can pass. Conversely suppose it has one. Choose the largest
\(j\) for which \(L_j\) contains such a vector. This index is less than
\(N\), and \(L_{j+1}\) contains no nonzero vector of energy at most \(B\).
The chosen vector has the form \(\Pi^jx\), with
\(x\in\delta_a+\Pi L\) for some \(a\ne0\). The call for \((j,a)\) therefore
satisfies both the promise and the existence condition in (4). Its success
alone suffices, regardless of what happens in the other calls.

Each threshold uses \(N(2^r-1)\) calls and has no false positive after exact
verification; on a yes instance it succeeds with probability at least
\(2/3\). Repetition gives any required inverse-polynomial error bound.
Binary search for the smallest successful threshold then yields an exact
shortest vector, with total success at least \(2/3\).

This is a polynomial number of calls for fixed \(r\): \(N=O(n\log U)\),
and binary search has \(O(\log U)\) steps. The index \(j\), the matrix
\(\Pi^j\), the energy \(Q_j\), and Smith representatives all have polynomial
description length in the original input. In particular the proposed
decoder's quasipolynomial bound would compose to the required uniform
quasipolynomial exact-SVP bound. This implication does not assume that an
unpromised call succeeds or returns an optimizer.

Conversely, a solver for the full target would implement (4) without a
stronger optimization oracle. Set \(M_a=\Pi L+\mathbb Z\delta_a\).
Because \(J\delta_a-\delta_a\in\Pi L\), this is an \(R_k\)-submodule,
with the inherited integral metric, the same module rank, and
\([L:M_a]=2^{r-1}\). It is the disjoint union of \(\Pi L\) and
\(\delta_a+\Pi L\). On a promised yes instance, every shortest nonzero
vector in \(M_a\) must lie in the latter coset and have energy at most
\(B\). Hermite normal form constructs a basis and the restricted scalar
action in polynomial time. Applying exact SVP to \(M_a\), and checking its
answer, therefore implements (4). The promised formulation is polynomially
equivalent to the original target; unrestricted minimization of every affine
coset is not being assumed necessary.

**The geometry of the promise.** Write

\[
m_a=\min_{x\in\delta_a+\Pi L}Q(x),\qquad
\mu=\min_{0\ne y\in\Pi L}Q(y).
\]

For \(n\ge2\),

\[
\mu\le2m_a.
\tag{6}
\]

To see this, choose a minimizer \(v\). Both \(v-Jv\) and \(v+Jv\) lie in
\(\Pi L\): \(J\) acts trivially on \(L/\Pi L\), and this quotient has
characteristic two. Neither vector is zero, since \(J\) has no eigenvalue
\(1\) or \(-1\) when \(n\ge2\). Their energies sum to \(4Q(v)\), by
the parallelogram identity and invariance of \(Q\). At least one has energy
at most \(2Q(v)\), proving (6).

For a promised yes instance of (4),

\[
m_a\le B<\mu\le2m_a.
\tag{7}
\]

In particular \(L_B=\lfloor B/2\rfloor+1\) is a certified integral lower
bound for the energy of every point in this coset on a promised instance.
It is computed from the threshold, not from an unknown minimizer. A quantum
implementation using this bound must still define valid operations outside
the promise, since those calls also occur in the reduction.

The factor two in (6) is sharp: for the standard coefficient lattice
\(\mathbb Z[\zeta_{2n}]\), the primitive coset of \(1\) has minimum energy
one, while \(\Pi L\) is the even coefficient-sum sublattice and has minimum
energy two, attained by \(1-\zeta_{2n}\).

Thus this is not a small-noise unique-point decoding problem. The distance
of a closest coset point from the origin is at least \(1/\sqrt2\) times
the minimum length in \(\Pi L\), and there is an entire scalar orbit of
equally close points. A quantum reduction must use this orbit structure;
a proof based on assuming an arbitrarily large uniqueness gap cannot apply.

**The quantum step still to construct.** The constructive target is now a
bounded-energy sampler on the fixed order-two torsor (2), under (4), with
quasipolynomial total cost and nonnegligible probability of returning a point
inside the bound. The previously checked scalar phase-state fusion can be
used only after a compatible family of samples is actually constructed.
Neither a coherent list of bounded-energy points, nor common-secret coset
samples, nor an efficient low-temperature Gibbs state is assumed here.

The next proof attempt is to construct this sampler directly from the known
affine action and the invariant quadratic form, and then bound its
normalization or spectral gap using fixed ring rank. No such bound is proved
in this draft. The promise reduction above supplies the exact target and
its composition with SVP, rather than a proof of the missing sampler.

The next [sampler investigation](PRIMITIVE_SAMPLER_ATTEMPT.md) works out
two concrete constructions in mathematical prose. It derives an exponential
ball-collision loss on a promised rank-one family, and an exponential Voronoi
facet count on another integral rank-one family with an easy primitive answer.
These rule out those particular explicit implementations, not the desired
implicit quantum decoder or the full exact-SVP theorem.
For the latter family the same investigation constructs an exact implicit
closest-point dynamic program with two prefix sums and polynomial bit cost.
Its extension to the cross terms of a general invariant metric is unproved.
