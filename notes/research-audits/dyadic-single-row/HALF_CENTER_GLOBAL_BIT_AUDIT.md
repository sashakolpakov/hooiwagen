# One half-center query: decoding audit and the coefficient-kernel cost

Alexander Kolpakov

The [half-center global-bit reduction](HALF_CENTER_GLOBAL_BIT.md) passes the independent proof audit and an isolated exact replay. It converts every fixed-rank graph source into one canonical half-center query, with deterministic decoding of every exact closest point on YES inputs. A sufficiently accurate full shifted sample also decodes with probability above \(0.99\). It supplies no algorithm for that query.

## What the construction preserves

Extend the original degree \(n\) to \(N=nt\), where \(t\) is the least dyadic integer at least the source track count \(m\). The extended coefficient metric is an orthogonal sum of copies of the source. Every extended shortest word has exactly one occupied base block. Its original free parameters cannot all be even, or division by two would shorten it.

For \(A u=\sum_{i=1}^m Z^{i-1}u_i\), the \(m\) parameter lanes in one base block occupy distinct exponent classes modulo \(t\). Hence \(Au\) has a nonzero binary coefficient, and a signed rotation can place such a coefficient at position zero. Rotation commutes with both the graph matrix and \(A\). This proves existence of a minimum satisfying the designated reading without supplying its location.

In the two auxiliary rows, off-site targets \((1,0)\) have minimum joint cost one at either parity of \(Au+y\), with two minimizing lifts. At site zero, targets \((1,1)\) have minimum zero for odd parity and two for even parity. Therefore, with the primary note's \(F=W(N-1)\), the exact minimum is
\[
 F+\min(2\mu,2B+1).
\]
On YES every minimum has zero sentinel and a source-minimizing payload. On NO every minimum has zero payload and sentinel \(+1\) or \(-1\). Other signed monomial sentinel locations do not attain the floor. The auxiliary minimizers can be exponentially numerous; the reduction uses their formula, not their enumeration.

The change of free parameters \(V\) fixes sentinel and payload and sends the last unit vector to twice the half-period. The target determinant is constant at every embedding. To obtain the stated metric comparison after the final row-sum matrix \(C\), the elementary factorization must begin with \(C^{-1}\sigma PV\). This cancellation is present in the finite implementation and in the corrected primary proof.

The full-ring modulo-four Jordan prescription gives the canonical graph and preserves the sentinel parity. The block determinant identity gives an integral lattice translation from \(Me_p/2\) to \(c_0=(0,\ldots,0,Q'/2)\); its first lane is even. Thus the fixed public center has precisely the intended bit, without an uncharged shift oracle.

## Probability and extraction

Every parameter tuple through source grade \(e+j\) injects into the written integer tuple of sentinel, physical payload and two residuals. Its ordinary squared norm is at most \(e+j\). The primary box bound, global relative metric comparison and scale choice bound the total mass above minimum **source** grade by \(1/255\) times one source-minimizing lift's mass.

This is not a probability bound for the smallest physical distance after rounding. Rounding can split the source's tied lifts. Nevertheless every physical closest point belongs to the minimum source grade, and every sample in that grade decodes correctly. These are exactly the guarantees needed for the theorem.

Extraction is explicit: translate back by \(f\), apply \(VM^{-1}\), read the payload, and find its one occupied base block. Applying the original \(G\) to that block gives a shortest source word. A closest-point or sample supplier is still required. Calling this procedure at an input basis-vector energy supplies a YES instance and therefore a direct search reduction.

The output uses \(m+3\) tracks and degree \(N<2mn\), with polynomial written size at fixed rank. Binary heights remain charged; a modulus with thousands of bits is not a small numerical alphabet.

## Independent finite replay

The [archived protocol](half-center-replay/PROTOCOL.md) and implementation test degree-two sources with slopes \(1\), \(63\), and \(1+2X\), modulus \(64\), and threshold two. An [isolated independent replay](../../../code/research-audits/dyadic-single-row/half-center-replay/root-replay.json) reproduced stdout byte for byte and every JSON field. Protocol, source, helper and original-results hashes were unchanged.

| Slope | Source squared minimum | Payload candidates admitted / tested | Affine lifts priced | Minimum source-grade lifts | Physical closest points | Physical bit |
|---|---:|---:|---:|---:|---:|---:|
| \(1\) | 2 | 9 / 6,561 | 32 | 16 | 2 | 0 |
| \(63\) | 2 | 9 / 6,561 | 48 | 32 | 2 | 0 |
| \(1+2X\) | 6 | 1 / 6,561 | 16 | 16 | 2 | 1 |

The independent source searches inspected 81, 81 and 625 coefficient candidates, respectively. The augmented searches rejected 6,432 payload candidates per case by the energy cap, then 120, 120 and 128 by congruence. The actual outputs have dimension twenty and a 5,281-bit modulus. The rational operator bound excludes every omitted source grade from the closest shell. Every closest point in the two YES cases decoded to an original minimum. There were no failed assertions, and the replay took 11.408 seconds locally.

This verifies the construction on the fixed cases. It is neither a quantum experiment nor a standalone unrestricted CVP solver. The large unrounded multiplicities and the two rounded closest points are reported separately.

## A coefficient constraint does not retain the scalar action for free

The proposed recursive step must account for the following exact calculation. Let \(R_N=\mathbb Z[Z]/(Z^N+1)\), and
\[
 K=\{x\in R_N:[Z^0]x\equiv0\pmod2\}.
\]
Its multiplier order \(\{a\in\mathbb Q(\zeta_{2N}):aK\subseteq K\}\) is
\[
 \mathbb Z+2R_N.
\]
Indeed \(Z\in K\) forces every multiplier into \(R_N\), since \(Z\) is a unit. Multiplication by each \(Z^j\), \(1\le j<N\), then forces every nonconstant coefficient of \(a\) to be even. These conditions are also sufficient. In particular \(K\) is not an \(R_d\)-module for any standard dyadic subfield degree \(d\ge2\).

For \(d\mid N\), let \(R_d\) act through \(Z^{N/d}\). The largest \(R_d\)-stable sublattice inside \(K\) is
\[
 K_d=\{x:[Z^{jN/d}]x\equiv0\pmod2\text{ for }0\le j<d\}.
\]
The \(d\) checks are independent, and stability follows by rotating this coefficient block. Thus
\[
 [K:K_d]=2^{d-1}.
\]
The smallest \(R_d\)-stable overlattice containing \(K\) is all of \(R_N\) when \(d\ge2\), of index two over \(K\): the missing constant vector is obtained by multiplying a suitable nonconstant unit monomial in \(K\) by a power of \(Z^{N/d}\).

For a primitive ring-linear row such as \(\Phi(u,y)=Au+y\), an explicit unimodular coordinate change makes \(\Phi\) the first coordinate. The same calculations then apply to its single coefficient-parity kernel in a module of any fixed rank.

Restoring an inner \(R_d\)-module and explicitly enumerating its cosets costs \(2^{d-1}\); restricting scalars at the same time changes ring rank \(r\) to \(rN/d\). Taking \(d\) polylogarithmic keeps this coset enumeration quasipolynomial but loses the small-rank guarantee. Taking \(d\) large enough to retain polylogarithmic rank makes the coset enumeration superquasipolynomial. The old marked small-rank decoder cannot simply be applied to the coefficient kernel as though its action were still integral.

This is a limitation of that inner-core implementation, not a lower bound for every recursive algorithm. Passing to the index-two outer hull is cheap, but the coefficient constraint must then be retained and optimized. Its small index alone does not price its exact affine minimum, nor justify using only the hull's first shell. A direct constraint-aware operation remains possible and remains to be constructed.

## A winning fiber and arbitrary alternative markings

The separate [winning-coordinate control](WINNING_ODD_COORDINATE_FIBER.md) passes an independent read-only proof check. Put \(c=2^s\), \(a=4c+1\), \(b=3c+1\), \(Q=(4c)^4\), and \(H=(b+cQ)/a\). The scalar coefficient graph is an orthogonal sum of planar lattices. Its squared minimum is \(E=a^2+b^2<Q\), and its entire first shell is the \(2n\) signed placements of \((a,b)\). Indeed every coefficient pair through that cap has \(ay-bx\) both divisible by \(Q\) and smaller than \(Q\) in absolute value, so it is zero; \(\gcd(a,b)=1\) finishes the classification.

The winning odd-coordinate fiber requires \(k=\pm a\). A sign-symmetric proposal nonincreasing in \(|k|\) on the odd integers assigns probability at most \(2/(a+1)\) to those two values. The bound holds conditionally after each previous observation if every fresh proposal retains that property. Thus even free exact integer completion gives success probability at most \(2T/(a+1)\) in \(T\) proposals. It does not cover input-dependent centers, deducing an unproposed coordinate, or general input-guided optimization. Planar Gauss reduction solves the same example in polynomial bit time.

There is an intrinsic obstruction as well. The even-coordinate kernel \(K=\{(x,Hx+Qz):x_0\equiv0\pmod2\}\) retains exactly the \(2(n-1)\) minimum placements away from site zero. Their rational span has dimension \(n-1\), which is odd. Every linear lattice isometry preserves that span. Any compatible action of a dyadic field of even degree would make it a vector space over that field, forcing its rational dimension to be even. Consequently this kernel admits no such action, even after changing all marked coordinates. A reducible cyclic action with trivial components is not a field action and is not excluded by this argument.

This also rules out a natural orthogonal stabilization. Let \(A_1,\ldots,A_j\) be lattices each carrying a compatible even-degree field action, with squared minima at least \(E\). The shortest span of \(K\perp A_1\perp\cdots\perp A_j\) has dimension \(n-1\) plus an even number: a summand at minimum \(E\) contributes an even-dimensional invariant shortest span, and a more expensive summand contributes zero. Hence the stabilized lattice still admits no compatible even-degree field action. Adding a cheaper summand instead puts the desired kernel words above the new first shell; a first-shell routine alone then does not recover them. This does not exclude coupled embeddings, metric changes, or an algorithm that actually prices the higher shell.

## Relation to the actual target

The result is an unrestricted reduction with a directly decoded output, and its pooling avoids a separate query for each unknown odd coefficient. It is not an assumption-removing solver. The distinct [shifted-bit hardness construction](HALF_CENTER_THERMAL_BIT_HARDNESS.md) shows why asking for a generic sampler at this fixed center is a strong computational requirement even on graphs with known homogeneous minima.

The next useful result must implement the constrained computation or a minimum-bearing transition with its work charged. Repeating the reduction, adding a supplied sampler, or treating the coefficient kernel as a lower-field module without the costs above would not establish progress on the missing algorithm.
