# Lifting low-rank residue profiles with small coordinate projections

Let \(F=\mathbb Q(Z)\), where \(Z\) has dyadic conductor and degree \(m\), and let \(S=\mathbb Z[Z]\). Write a physical word as \(x\in S^k\) in orthogonal lower-field slots. Suppose its squared coefficient norm is at most \(B\ge1\). The original lattice and any additional metric are kept for the final search. Under a different metric, a valid coefficient norm bound \(B\) suffices for the projection steps.

At pairwise distinct prime ideals \(\mathfrak q_j\subset S\), suppose written linear spaces \(W_j\subset(S/\mathfrak q_j)^k\) describe the reduction of the **same** unknown physical word. Their dimensions can be small even when the original profile is a large rational family with independent multiplying scalars. The following algorithms lift this information to one exact \(F\)-linear space. They need neither a named parameter nor any exact coordinate of \(x\).

## One prime and one set of pivot coordinates

For one \(W\) of rank \(r<k\), choose \(r\) independent coordinate functionals \(I\) on \(W\). Each other coordinate \(i\) gives a homogeneous congruence \(x_i=a_i x_I\bmod\mathfrak q\). Its lattice on \(S^{r+1}\) has coefficient covolume \(N\mathfrak q\), since the coefficient of \(x_i\) is one. Assume
\[
                         N\mathfrak q > B^{m(r+1)/2}.
\]
Compute the canonical filtration prefix of each such lattice with normalized determinant at most \(\sqrt B\). Uniqueness and the \(Z\)-rotation make its rational span an \(F\)-space. Every projected target lies in that span. Indeed, outside the prefix its \(Z\)-rotations would give a rank-\(m\) lattice in the orthogonal quotient of normalized determinant at most \(\sqrt B\), by orthogonal projection and Hadamard. That contradicts the slope bound of the quotient. The prefix has rank \(s\le r\) over \(F\) by its slope bound and the full covolume. [Filtration argument](RELATIVE_TARGET_FORMS.md)

Projection of the prefix to \(I\) is injective. Otherwise its \(F\)-span contains the \(i\)-axis. Its integral intersection with that axis has covolume at least \(N\mathfrak q\) because of the same homogeneous congruence. Orthogonal projection to the other coordinates is integral and has covolume at least one, by rounding-free integer minors. Covolumes multiply along this coordinate kernel and image. This contradicts the prefix's upper bound \(B^{ms/2}\). Consequently the extra coordinate is an \(F\)-linear function on the projected prefix. Intersect these pivot images over the \(k-r\) projections, then append their individual \(F\)-linear functions. The result has rank at most \(r\) over \(F\) and contains every affordable covered word. If the common image is zero the covered part has no nonzero short word.

The cost is \(k-r\) rank-\(r+1\) module filtration calls and polynomial linear algebra in the written data and returned bases. Intersect the resulting space with the original lattice and use the original metric. For polylogarithmic \(r\) and field degree \(m\), the quantum calls and the final ordinary exact search in dimension at most \(mr\) have quasipolynomial total cost. If \(m\) is larger, the same procedure gives a strict rank cut whose child search still has to be priced.

## Unrelated local spaces at several primes

A single set of pivot coordinates can also handle different \(W_j\), including incompatible local coordinate bases. Put \(w_j=\log N\mathfrak q_j\), \(W_*=\sum_j w_j\) and \(\bar r=\sum_j w_j\dim W_j/W_*\). Start with \(I=\varnothing\). Append any coordinate that raises
\[
                        \sum_j w_j\dim\operatorname{pr}_I W_j
\]
by more than \(W_*/2\). There are at most \(2\bar r\) additions. Each comparison is exact by using products of prime norms and a square. When the process stops, for each remaining coordinate \(i\) the rank gain is zero on at least half the total prime log norm. At each of those primes, \(x_i\) is a known linear function of the pivot residues, obtained by row solving. Use only those primes for this coordinate and denote their ideal product by \(\mathfrak a_i\). The joined lattice on \(S^{I\cup\{i\}}\) has covolume \(N\mathfrak a_i\) by the Chinese remainder theorem. The same number bounds the covolume of the projected prefix's possible axis kernel below.

Thus the construction and its rank bound apply when
\[
                        N\mathfrak a_i > B^{m(|I|+1)/2}
                        \quad\text{for every }i\notin I.
\]
One sufficient bound is \(W_*>m(2\bar r+1)\log B\). One can use a rational fraction other than \(1/2\): an increment threshold \(\epsilon W_*\) gives at most \(\bar r/\epsilon\) pivots and useful mass at least \((1-\epsilon)W_*\) per remaining coordinate. For each candidate bank use the computed products as the acceptance test. Primes at different residual slots may supply different lists. Combining those lists still requires a paid bank of choices or a separate coverage argument. Given a written congruence \(x_i=a_i x_I\bmod\mathfrak q^h\) one can use the corresponding prime-power norm in exactly the same filtration test. Rank at the first digit alone cannot justify the congruence at the higher precision.

An alternative for unrelated residue spaces uses every \((r+1)\)-coordinate projection with \(r\) a desired output bound. If the product of the projected indices always exceeds \(B^{m(r+1)/2}\), apply the filtration to each joined projection and intersect all preimages. Their intersection has \(F\)-rank at most \(r\), since rank greater than \(r\) would give an \((r+1)\)-coordinate projection of full rank. This costs \(k^{O(r+1)}\) calls. It can preserve a sharper rank when there is no good small common pivot set.

## Native replay

At \(n=8,p=881,\omega=767\) the source is the 144 native words of squared length 16. From these, six seeded groups of four donors supply two signed-sum candidates per group. The seed and number of trials were selected on this previously studied fixture. Each trial uses the **reductions** of its two candidates to form \(W\), without a shortest word, a parameter or a supplied target ratio. On the successful trial the two candidates have energies 36 and 44. The local fields are Gaussian and \(881>7^3\). The replay uses exact bounded enumeration in the fixed six-dimensional projected lattices to obtain their spans of short words, in place of the general filtration. Their lifted intersection has Gaussian rank one and yields four original shortest words. All six direct characteristic-zero donor planes miss the cap. Independent enumeration of the original ball verifies 16 minima at squared length seven. [Exact replay](../code/experiments/coordinate_profile_lift.py)

This result prices a covering space that can describe several scales and have spurious residue points. Uniform quasipolynomial complexity still requires obtaining a covering bank or a preserving cut from arbitrary inputs.

When most native mass lies in an unknown low-rank space, root covariance supplies a separate way to find exact field equations. At small ordinary dimension, a heavy physical word can also be recovered using approximate histograms of one scalar mark at a time. [Covariance rank cuts](COVARIANCE_FIELD_RANK_CUT.md) · [Single-mark word recovery](SINGLE_MARK_NATIVE_RECOVERY.md)
