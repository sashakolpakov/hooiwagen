# What remains after a rank-one covariance and its line are supplied

Alexander Kolpakov

The [covariance gap](HERMITIAN_COVARIANCE_GAP.md) passes independent proof checks and an exact replay. Its false tensors are positive, integral in the specified tensor lattice, and factorizable at every completion, but not globally by a lattice word. This is compatible with the earlier quartic PID theorem. The remaining task is global integral lifting with the physical objective, not recovering the field line.

## Verified scope of the gap

For \(\Gamma=GR^2\), the integer **span** of word covariances is \(G\operatorname{Herm}_2(R)G^\dagger\). This is a signed integer span; it is not the cone of sums of genuine covariances with nonnegative coefficients. For a tensor positive at every embedding, field rank two forces mean trace at least \(2Q\). Equality forces \(C=QI_2\), which is outside this tensor lattice when \(4\mid Q\) and \(H\equiv1\bmod2R\), because the constant coefficient of \((1+H\bar H)/Q\) is nonintegral.

For \(U=A/\bar A\), the product-local generator \(b_\ell/\bar b_\ell\) has absolute square one at each rational prime, including the ramified prime. The primary construction therefore supplies compatible local factors at every precision. Its trace gap nevertheless excludes every global factor in \(\Gamma\). The coefficient-support argument makes the exponentially many proposed tensors distinct; their common line does not make them distinct acquisition problems that an algorithm must enumerate.

The proportion statement should specify the subgroup
\[
 \mathcal H=\operatorname{im}\bigl(\mathrm{Cl}(R)\longrightarrow\mathrm{Cl}(R),
                  [A]\longmapsto[A/\bar A]\bigr).
\]
The [class-minimum theorem](../../IDEAL_CLASS_MINIMUM.md) gives the asserted proportion and polynomial-height existence there. It does not supply an efficient procedure for acquiring a representative of a prescribed class merely from that existence statement.

## Why quartic PID extraction does not factor these tensors

Let \(S=\mathbb Z[\zeta_8]\), \(d=n/4\), and use the orthonormal relative coefficient basis \(1,\zeta,\ldots,\zeta^{d-1}\). Let \(\rho\) denote the regular representation from \(K\) to \(d\)-dimensional matrices over \(\mathbb Q(\zeta_8)\), extended to block matrices. A full-field rank-one covariance satisfies
\[
 \operatorname{rank}_S\rho(C)=d,
 \qquad
 \operatorname{av}_S\operatorname{tr}\rho(C)
       =d\,\operatorname{av}_K\operatorname{tr}C.
\]
Here rank means rank over the fraction field of \(S\). Restriction of the operator is not the outer product of one expanded vector. For a genuine \(C=vv^\dagger\),
\[
 \rho(C)=\sum_{j=0}^{d-1}
      \operatorname{coord}(\zeta^jv)
      \operatorname{coord}(\zeta^jv)^\dagger.
\]
The same trace scaling holds in an integral native basis with its physical Gram matrix. Dividing by \(d\) restores the energy but generally destroys integrality. Already the scalar \(C=1\) becomes \(I_d/d\), whereas a true quartic outer product for the word one is the integral matrix \(e_0e_0^\dagger\). Selecting a global integral lift retains cross-block information that the full-field covariance has compressed.

The [quartic theorem](../../QUARTIC_HERMITIAN_TRACE.md) prices extraction from a **supplied minimizing integral PSD matrix**. At that optimum its rank is at most two, so extraction uses at most eight real dimensions. Finding that matrix is explicitly unresolved: there are \(n^2/8\) integer variables for its native rank-one formulation and \(n^2/2\) for a two-track graph. A nonprincipal full-field line becomes free over the quartic PID with rank \(d\), not bounded rank. Neither PID freeness nor restriction of the false tensor supplies the minimizing integral matrix.

## A supplied moment: one cheap branch and the remaining class condition

Write the supplied line as \(Kw\), with saturated coefficient ideal
\[
 I=\{x\in K:wx\in\Gamma\}.
\]
A moment \(C=hww^\dagger\), \(h\) totally positive, has a global lattice-word factor precisely when
\[
 x\in I,\qquad x\bar x=h.
\tag{1}
\]
Its field line and even a rational factor do not impose the integral condition in (1).

There is a polynomial-time branch that must not be overlooked. If \(I\bar I=hR\), any factor in (1) generates \(I\): the integral cofactor \((x)I^{-1}\) has absolute norm one. The prescribed-generator algorithm decides and constructs exactly such a generator. In the primary example \(C_0=m^2ww^\dagger\), equation (1) becomes \(z\in U\), \(z\bar z=1\), so the test on \((U,1)\) rejects the first false tensor without searching profiles. This is a deterministic polynomial-time operation. [Lenstra–Silverberg, Theorem 1.3](https://arxiv.org/pdf/1706.07373#page=2)

For general \(h\), the unknown integral cofactor instead satisfies
\[
 \mathfrak a=(x)I^{-1},\qquad
 \mathfrak a\bar{\mathfrak a}=h(I\bar I)^{-1},\qquad
 (\mathfrak a I,h)\text{ is trivial as a polarized ideal class}.
\tag{2}
\]
At a conjugate prime pair, the two exponents sum to a fixed value and must remain nonnegative. The [existing bounded class-product algorithm](../../WITTPIC_ALLOCATION.md) genuinely merges equal reachable polarized classes instead of enumerating every allocation. Its cost is bounded by the square of the number of retained classes times the total exponent-range size, with polynomial-time ideal operations and prescribed-generator tests. No uniform quasipolynomial bound for those retained states is known here. An unrestricted class relation does not enforce the exponent intervals, and one cannot replace this constrained search by an unpriced group operation.

This distinguishes two tasks. Lifting an arbitrary specified moment is stronger than the original shortest-vector objective. The [two-prime-orbit prescribed-norm construction](../../TWO_ORBIT_PRESCRIBED_NORM_HARDNESS.md) already gives nonuniform NP-hardness, with polynomial classical advice, for norm-one lifting in a fractional ideal even with the support and class relations supplied. A rational field factor is known and local integral solutions exist. Crucially, that construction's targets cannot be shortest under any positive invariant metric, by its cofactor bound. Its hardness is therefore not a hardness proof for minimum-profile lifting.

Alternatively, finding *some* minimum on the supplied winning line means minimizing
\[
 \operatorname{av}\bigl((w^\dagger w)x\bar x\bigr),\qquad 0\ne x\in I.
\]
The [existing rational-line recovery](../../DYADIC_GRAPH_RATIONAL_LINE.md) already supplies such a line in polynomial time on unrestricted rank-one compiler outputs. Their arbitrary ideal class and physical optimization survive on it. No uniformly priced joint class-and-physical optimizer for this remaining problem was found in this audit. The prescribed-generator branch and bounded class merging are actual operations; neither establishes the unrestricted bound.

## Minimality alone does not bound the allocation-state count

There is a direct test of the existing class-merging operation on an **actual shortest profile**, rather than on the above-first-shell prescribed-norm examples. Let \(p\equiv1\pmod{2n}\) be prime and choose \(t\) distinct conjugate pairs \(\{P_j,\bar P_j\}\) above it, where
\[
 t=\left\lfloor\frac{n}{8\log_2p}\right\rfloor.
\]
For a binary mask \(\epsilon\), let \(A_\epsilon\) choose one prime from each pair and put \(I=A_\epsilon^{-1}\). Its denominator norm is \(p^t\le2^{n/8}\). The [small-denominator theorem](../../SMALL_DENOMINATOR_SVP.md) implies that every nonroot in \(I\) has coefficient squared length at least \(\sqrt2>1\). Thus its complete first shell is the \(2n\) signed coefficient units. For an integral Gram input use the metric \(q=pq_0\): the ideal \(pI\bar I\) is integral, so the coefficient trace pairing is integral. The raw shortest energy and Hermitian profile are then both \(p\); the prescribed equation after division by the known metric scalar is \(x\bar x=1\).

The cofactor support
\[
 (I\bar I)^{-1}=\prod_{j=1}^tP_j\bar P_j
\]
does not depend on the mask. Of the \(2^t\) allocations, precisely \(A_\epsilon\) supplies the norm-one factors: every such factor is a root, hence has cofactor \((x)I^{-1}=A_\epsilon\).

More strongly, **no two states merge at any prefix** of the bounded-product algorithm. Put \(C_j=P_j/\bar P_j\). Equality of the polarized classes of two length-\(i\) prefix products would give a generator \(z\) of
\[
 U=\prod_{j=1}^i C_j^{b_j-b'_j},\qquad z\bar z=1.
\]
The denominator ideal of \(z\) is the negative part of \(U\), of norm \(p^{\operatorname{dist}(b,b')}\le p^t<2^{n/4}\). The same denominator theorem makes \(z\) a root. Then \(U=R\), and unique factorization of ideals gives \(b=b'\). Consequently the explicit equality-merging list has exactly \(2^i\) entries at level \(i\). For polynomial-size split primes this is \(\exp(\Theta(n/\log n))\) at its last level, even though the profile is certified shortest. This is an exact state-count argument, not a computational experiment or a lower bound for a different implicit representation.

Even the extra necessary condition that one be shortest in the cofactor overideal does not prune this example: every candidate \(A_\epsilon^{-1}\) has the same root-only first shell by the denominator theorem. The example is deliberately easy as an SVP input: the written ideal reveals \(A_\epsilon=I^{-1}\), and the coefficient units solve it immediately. Its normalized minimum is also within the old trace solver. It disproves only the proposed reason that *being a shortest profile* forces a quasipolynomial number of distinct reachable allocation classes. A successful collective optimizer must exploit more than this equality-merging list or uniform sampling of its allocations. The [independent allocation audit](SHORTEST_PROFILE_ALLOCATION_AUDIT.md) supplies the determinant calculation and a checked extension with normalized minimum \(\Theta(n^{1/4})\). There the same failed merging and candidate-twist tests survive beyond the trace range, but an arbitrary smaller-field SVP remains to be solved; constructing the example is not an algorithm for acquiring that base minimum.

## What the local relaxation actually optimizes

The [all-rank extension](COVARIANCE_MINIMUM_AND_IDEAL_TWISTS.md) also passes an independent check. If an eligible PSD tensor has field rank \(s\) and image \(W\), saturation and projectivity make \(L\cap W\) a direct summand. Retraction on both tensor factors gives the determinant-ideal inclusion needed for
\[
 \tau(C)\ge s\,\operatorname{covol}(L\cap W)^{2/(ns)},
 \qquad
 \mu(L)\le\frac{\gamma_{ns}}s\tau(C).
\]
Consequently the gap is at most \(n\), independently of ring rank. The existing class family makes its order sharp even with a rank-one tensor factorizable at every place.

More precisely, the local-rank-one relaxation computes
\[
 m_{\mathrm{loc}}(L)=\min_{U\bar U=R}\mu(UL)
\]
with the metric held fixed. Local norm-one scalar changes give one inclusion. For the converse, local factors of a supplied Hermitian rank-one tensor imply a global field norm by the cyclic Hasse norm theorem; the local discrepancies define the unitary ideal \(U\). This is an equality of optimization problems, not a procedure for returning the shortest vector in the original ideal class. The ideal-arithmetic construction in the primary note does construct an appropriate twisted module from a supplied tensor, without computing that global norm witness.

Every scalar-stable saturated subspace has unchanged covolume under such a twist, since \(N(U)=1\). The canonical filtration is scalar-stable by its uniqueness, so its subspaces and slopes do not distinguish these twists. In particular a unitary rank-one ideal always has local-relaxation value one, although its original minimum can have order \(n\). A method using only these relaxation values and filtration slopes has discarded precisely the ideal-class information that distinguishes those minima; processing the original written module by other operations remains possible.

## A supplied rank-one symmetric moment over the real field

Restricting to the maximal real field \(F=K^+\) retains more information. For a nonzero symmetric \(F\)-rank-one matrix \(D\), choose \(j\) with \(D_{jj}\ne0\), put \(a=D_{jj}\), and set \(u_i=D_{ij}/a\). Then \(D=a uu^{\mathsf T}\). A global factor exists exactly when \(a\) is a square in \(F\), and its only possibilities are \(\pm\sqrt a\,u\). Factoring \(Z^2-a\) over the written number field and checking actual lattice membership therefore prices this supplied-matrix task in polynomial bit time. No search through local factors is needed. [A. K. Lenstra, polynomial factorization over number fields](https://ir.cwi.nl/pub/2541/2541D.pdf)

If a factor in the restricted lattice exists at every finite completion, then it exists globally. Otherwise the nontrivial quadratic extension \(F(\sqrt a)/F\) would have a nonsplit finite prime, contradicting local squareness. Once \(a=t^2\) in \(F\), every local factor differs from \(tu\) only by a sign; lattice membership is unchanged by that sign. Membership everywhere finite is membership in the original lattice. This is the ordinary local-global square-class argument. [Chebotarev and its quadratic case, Milne, Theorem 8.31 and Example 8.35](https://www.jmilne.org/math/CourseNotes/ANT.pdf#page=149)

The actual restricted lattice must be retained; one cannot replace it by a coefficient module merely by writing \(K=F(i)\). The existing complex rank-one false tensors become real operator rank two. They do not refute the supplied **real-rank-one** statement. Conversely, imposing this stronger rank and integral-lift condition requires the relative-phase information that was absent from the complex covariance. The extraction result does not acquire that finer matrix. Dropping the real rank-one requirement again admits the relaxation gap.

The weaker proposal to require square principal minors has an exact counterexample below a known first shell. Use the [degree-32 unitary ideal](../../WITTPIC_ALLOCATION.md#an-unconditional-order-17-example) \(U=P_{193}/\bar P_{193}\), with \(\mu(U)=3\), and retain its actual lattice in physical \(F(i)\) coordinates. The matrix \(D=I_2\) has cost two, and every principal minor is the global square one. It nevertheless belongs to the actual integral symmetric tensor module. At each finite place a norm-one generator \(z\) of \(U\) gives
\[
 \operatorname{coord}(z)\operatorname{coord}(z)^{\mathsf T}
 +\operatorname{coord}(iz)\operatorname{coord}(iz)^{\mathsf T}=I_2.
\]
Both local words lie in \(U\), so local tensor membership at every place gives global tensor membership. There is no global lattice word through cost two. Thus PSD, tensor integrality and square principal minors cannot replace exact real rank one. This statement uses the indicated physical coordinates; principal-minor squareness is basis dependent.

A frozen exact HNF check confirms membership on the existing degree-32 ideal, without recomputing its minimum. The 32 basis squares and 496 polarizations span a rank-48 integer tensor lattice that already contains \(I_2\). Closing under the actual real integer ring enlarges this lattice by index 65,536 and preserves membership. The calculation uses the full fractional ideal, including its physical real-coordinate denominators, and took 0.249 seconds within a 60-second cap. This is a signed-span certificate, not a decomposition as a positive sum of global word covariances. [Protocol, source hashes and exact arithmetic](real-symmetric-ideal-control/AUDIT.md)

Keeping rank one but explicitly listing its local residues has a separate cost. Three is inert in \(F\), with residue field of size \(q=3^{n/2}\). In real-field rank \(s=2r\), the vectors with first coordinate nonzero give
\[
 \frac{(q-1)q^{s-1}}2
\]
distinct matrices \(xx^{\mathsf T}\), because two such vectors have the same outer product exactly when they differ by sign. These are already factorizable local rank-one matrices. Their explicit menu is exponential in \(n\), even at this one prime. This is not a count of matrices below the physical minimum, and does not exclude joint energy-sensitive selection; it prices only the literal local enumeration proposal.

## Independent exact replay

Both scripts were replayed in isolation on the existing degree-32 nonprincipal control, with original hashes preserved. The arithmetic check reproduced tensor trace
\[
 167754580422503634974.
\]
The independent PARI/GP run repriced all 1,024 signed source minima and found exact graph minimum
\[
 503263723625127475422
\]
with 64 signed ties. The compiler's separation inequalities exclude every graph word outside the repriced source shell. The arithmetic check took 0.068 seconds and the GP run 35.366 seconds, within its initial 60-second cap. Both exited successfully. [Independent report](../../../code/research-audits/dyadic-single-row/covariance-independent-replay.json)

This confirms the strict local-to-global covariance gap on the specified input. It is not a quantum experiment, a fresh distributional test, or a lower bound on collectively processing the common line. The published manuscript release was not changed.
