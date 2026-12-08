# Audit of the joint half-class minimum construction

Alexander Kolpakov

6 December 2026

Audited source: [HALF_CLASS_THETA_COUPLING.md](HALF_CLASS_THETA_COUPLING.md), SHA-256 `94176dc7f2d7d1b5e7c9495861602db9263aeba44053f6a35b90d8fde9fe987e`.

The frozen proof passes three independent checks: the prime-power guard and entire short-ball identity; hidden-coordinate recovery and its costs; and the exact and approximate matrix-rank claims. This is the stronger version with fixed lower degree m and growing minima. It replaces the earlier proposed constant-energy example; the two versions must not be conflated.

## The actual minimum and all competing vectors

For fixed epsilon, choose the fixed dyadic m as in the source. The prime is required to split in the upstairs field: p is 1 modulo 2n. Linnik's polynomial numerical bound makes direct prime and root search polynomial in n. This is not the much smaller prime window used in the repository's conditional hardness reductions.

For the lower ideals \(B_u=P^2\bar P^u\), AM–GM and the coefficient-cube bound give
\[
 p^{(4+2u)/m}\le T_u\le m p^{(4+2u)/m}.
\]
Thus \(T_0\ge n^{4/m}\) and \(T_1/T_0\ge p^{2/m}/m\to\infty\). Both minima and their complete first shells are computed by fixed-dimensional exact algorithms before the masks are chosen. No supplied-minimum oracle is concealed here. The constants may depend strongly on epsilon through m; these are asymptotic cost bounds, not practical benchmarks.

Every one of the four bit choices gives the literal inclusions
\[
 B_1R\subseteq I\subseteq AR,
 \qquad A=P^{-1}\bar P^{-2}.
\]
Without an overlap, \(B_0R\subseteq I\) also holds. Since \(NA=p^{-3}\), each nonzero lower-field coefficient block of a vector in AR has squared norm at least \(p^{-6/m}\). A word through \(T_1\) consequently has at most
\[
 T_1p^{6/m}\le m p^{12/m}\le\ell
\]
occupied blocks. This counts fractional blocks as well as integral ones.

The divisibility argument genuinely works at prime powers. Multiplication by \(p^2\) clears all coefficient denominators. At a run with valuation at least k, the evaluations vanish modulo \(p^{2+k}\), using compatible lifted roots. The Vandermonde nodes are the distinct residues \(\delta^a\) of the occupied block indices. Its determinant is a p-adic unit, so inversion over \(\mathbb Z_p\) forces every block to have valuation at least k. Reversed root order causes no change. Duplicating modulo-p equations would not suffice, but that is not what this proof does.

The virgin packet over P forces exponent two, the neutral packet over bar(P) forces integrality there, and an overlapping packet forces exponent one there. Together with the reverse inclusions, this proves the entire-ball identity through \(T_1\) with \(B_uR\), where u records whether an overlap exists. Orthogonality then proves the minimum is \(T_u\) and every shortest word occupies exactly one block. The first shell has exactly \((n/m)|\operatorname{Min}(B_u)|\) words.

This certificate does **not** enumerate the entire parent ball through \(T_1\). In the disjoint case that larger ball may contain many occupied blocks. Only the first shell is output; fixed-dimensional packing bounds its lower shell size by a constant depending on m, so its total output size is polynomial in n.

The packet budget is also valid. The inequality \(12C/m<\epsilon/2\) gives \(g\ge n^{1-\epsilon}\) eventually, after absorbing logarithms and fixed constants. It simultaneously leaves room for the two fixed packets. Written ideals have polynomial bit length: for example \(p^2I\) is integral of norm \(p^{2n}\).

## Hidden recovery really is a collective computation

For the known reference \(V_0\) and pole envelope \(D_0\), the source proves \(\log_2 ND_0\le n/32\). On the marked canonical input \((I',q_\alpha)\), form
\[
 J=D_0^{-1}V_0(I')^{-1},\qquad
 J\bar J=(\alpha)/(D_0\bar D_0).
\]
The prescribed-value decoder therefore has real cofactor norm **\(X=ND_0\)**, not its square. Its normalized bound is \(X^{2/n}\le2^{1/16}<2\), with fixed slack. The [existing norm-completion theorem](../../DYADIC_NORM_COMPLETION.md) prices its full search, including unsuccessful children, in quantum quasipolynomial bit time.

Every exact-verified output w has \(w\bar w=\alpha\), and \(wI'\) is unitary and contained in \(D_0^{-1}V_0\). For two outputs,
\[
 (w'/w)R=(w'I')\overline{wI'}
       \subseteq(D_0\bar D_0)^{-1}.
\]
Its denominator has norm at most \((ND_0)^2\le2^{n/16}\). The quotient has energy one, so the denominator theorem forces it to be integral; it is then a root of unity. All outputs give the same literal native ideal. There is no enumeration over the \(2^{2g}\) masks.

Valuation extraction and ideal equality checks recover and verify the native model. Fixed-dimensional SVP followed by the n/m block placements returns the entire first shell in the written input coordinates. Alternatively, the native contraction is exactly \(I\cap K_m=B_u\), as the maximum valuations over the two fibers show.

On the promise, a restart on no accepted transport gives **zero-error expected QP** as a corollary: every accepted output is verified and solves the problem, while each bounded trial succeeds with a fixed positive probability. This does not turn rejection outside the promise into a guaranteed terminating decision procedure. The frozen source states the weaker bounded-error bound.

The source assumes a marked integral unimodular input. An unknown positive rational squared scale c can separately be removed using \(c=(\det G)^{1/n}\), then restored in the reported minimum. A written ordinary ideal representative of a promised family class also suffices: the deterministic construction of \(C=\mathcal P_e(I/\bar I)\) gives a canonical unitary representative in the same class. This is valid on the promised anti-invariant class subgroup; outside it the operation drops the other component. An opaque group label or an unmarked Gram does not supply the same arithmetic access.

## Class counts and the separated-summary lower bounds

The source proves that distinct row and column masks give distinct extended ordinary ideal classes. The same norm-one quotient argument above proves the stronger statement that **all \(2^{2g}\) product ideals have different ordinary ideal classes**. If two were principal-equivalent, the principal unitary quotient would have a norm-one generator lying in \((D_0\bar D_0)^{-1}\). It would be a root, so the ideals would be equal; their quartet valuations then recover identical masks. This is not an additional count of ordinary unmarked Euclidean isometry classes.

The disjointness matrix D is an invertible tensor power. For the raw minimum matrix
\[
 V=(T_0-T_1)D+T_1\mathbf1\mathbf1^{\mathsf T},
\]
one has \(\mathbf1^{\mathsf T}D^{-1}\mathbf1=1\), and the determinant lemma proves full rank \(2^g\).

For a fixed c and \(V\le Y\le cV\), take \(k\ge1\) fixed with \((1-1/c)^k\le1/6\). Applying \((1-y/(cT_1))^k\) entrywise approximates the zero-one disjointness matrix to within 1/6 for sufficiently large n. Its rank is at most \((1+\operatorname{rank}Y)^k\). The sign-valued conversion is within 1/3 of the matrix in [Klivans–Sherstov, Theorem 4.2](https://web.cs.ucla.edu/~sherstov/pdf/agnostic-2007.pdf#page=12), proving \(\operatorname{rank}Y=2^{\Omega_c(\sqrt g)}\). Restricting to a multiple of four handles arbitrary g.

This lower bound is for uniformly accurate **sums of products of separate numerical summaries**. It is not a circuit, quantum-algorithm or nonlinear-compression lower bound. In native mask coordinates, a threshold on \(1/2-\sum_i S_iZ_i\) already decides disjointness using g+1 separated terms. The hidden decoder supplies those coordinates by a separately priced arithmetic operation.

## What is new here, and the remaining unrestricted step

[VANDERMONDE_SWITCH_SHELLS.md](../../VANDERMONDE_SWITCH_SHELLS.md#hidden-shortest-vector-search-at-polynomially-growing-normalized-minimum) already proves hidden QP search on large guarded families with growing normalized minima. [HIDDEN_SIGNED_IDEAL_SVP.md](../../HIDDEN_SIGNED_IDEAL_SVP.md) already supplies the reference-coordinate recovery. The new construction makes the **actual minimum depend jointly on two independently variable CM-factor classes**, with an unbounded ratio between its two values, and gives precise costs for separated representations while joint arithmetic remains feasible. It should not be advertised as the first hidden growing-minimum algorithm in the repository.

The guard provides a certificate beyond the earlier small-annihilator test in the literal native chart. Here the core is \(B_uR\), and its index in I is \(p^{(2+u)n/m}\). For rank one its quotient annihilator has the same norm, so \(W=(2+u)(n/m)\log_2p\), exceeding that test's \(n/(4m)\) threshold. The Vandermonde argument succeeds by using the actual long runs and the affordable block count instead. This comparison concerns this chart; it is not a lower bound against all alternative coordinates.

No unrestricted solver follows. Arbitrary inputs need not lie in the known reference neighborhood, and their affordable words need not have fewer occupied blocks than the available runs. Removing those restrictions requires a new global optimization or acquisition argument. This audit contains no numerical experiment for the new asymptotic construction; the earlier six-branch factor replay is not evidence for its growing-minimum shell theorem. The frozen primary and published releases were not edited.
