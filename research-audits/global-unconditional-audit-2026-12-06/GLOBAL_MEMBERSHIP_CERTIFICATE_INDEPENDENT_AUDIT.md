# Independent audit of globally acquired interval membership certificates

Full-text review of [GLOBAL_BOUNDED_DEGREE_MEMBERSHIP_CERTIFICATE.md](GLOBAL_BOUNDED_DEGREE_MEMBERSHIP_CERTIFICATE.md) and [GLOBAL_INTERVAL_FRAME_INDEPENDENT_AUDIT.md](GLOBAL_INTERVAL_FRAME_INDEPENDENT_AUDIT.md): **PASS**. The result is an unconditional zero-error acquisition theorem for a compact invariant membership certificate. It is not a quasipolynomial algorithm for minimizing over its finite real zero set. This review used source text and proofs only; no experiment, mathematical executable, source import, compilation or historical replay was performed.

## Published interface and error semantics

I checked the actual local definitions of `ModuleLattice`, `steps`, and `SolvesWithZeroError` in [Notions.lean](../../research_sources/formal-math/lattices/PaperDefs/P01/Notions.lean), the ordered approximation statement `MeetsTheoremBb` in [PartTwo.lean](../../research_sources/formal-math/lattices/PaperDefs/P01/PartTwo.lean), and its exported proof `theorem_Bb` in [Modules.lean](../../research_sources/formal-math/lattices/proof/QL/Papers/P01/Modules.lean). These are the already pinned sources described in [PUBLISHED_BOUNDARY.md](../../PUBLISHED_BOUNDARY.md); I did not rebuild or rerun their verification.

The approximation factor uses the ordinary dimension N, and the FIRST returned independent vector is bounded by Phi_N times lambda_1. The last dual vector is bounded by Phi_N times lambda_N. Rational positive Gram matrices and integral isometries are admitted; the dual input `(G^-1,J^-T)` has the same ring degree and module rank. Thus both uses of the theorem are legitimate for arbitrary admissible, possibly nonfree marked inputs.

`SolvesWithZeroError` bounds every run and permits only a correct output or explicit failure, with correct-output probability at least one half. Independently repeated capped calls therefore give success probability at least `1-epsilon` at logarithmic repetition overhead, with no false certificate. Repeating until success instead gives zero-error acquisition with constant expected overhead and almost-sure termination. These are distinct time conventions; the saved theorem states both correctly and does not promise certain success within a deterministic time cap. Its independent final acceptance test remains sound even without checking the approximation promises.

The written time expression is

    2^[C log^2((2n)^(C(r+1)^2) 2^(C(r+1)^4))] beta^C.

It is quasipolynomial in n when the original ring rank r is polylogarithmic in n, and has a fixed polynomial exponent in original written bits beta. Exact inversion of G and the acquired output matrices only causes polynomial bit-length overhead. Taking a fixed power of the published output-length bound preserves this time form. No arbitrary-rank polynomial or practical implementation assertion is justified or made.

## Full-dual rounding and independently verifiable width

Let D have the acquired independent dual rows. Writing `C=D^-1`, choosing an integral nearest-integer matrix K, and setting `R=I-KD` gives both `R=(C-K)D` and `I=KD+R`. Consequently D and R generate the ENTIRE integral dual in original coordinates, even if D has very large numerical determinant. The residual norm bound is `(N/2) max_i ||d_i||`. Together with the primal cap and length-unit transference, this proves the saved weaker bound

    sqrt(B) max_j ||a_j||_(G^-1) <= 121 N^4.

The inverse and rounding use polynomial bit work; they do not enumerate determinant-many cosets. There are at most 2N nonzero rows. An exact check of `I=KD+R`, integral entries, the original nonzero incumbent, and the rational inequalities `B a_j G^-1 a_j^T <= (121N^4)^2` suffices. In particular full dual generation is directly certified, rather than inferred from real independence or an unproved saturation step. The identity itself ensures full row span for the resulting frame.

## Polynomial, degree and zero-set claims

For `m=121N^4`, `d=2m+1`, the translated binomial is odd, integer-valued at all integers, and has exactly the simple real roots `-m,...,m`. The elementary bound `|f_m|<=1/(4d)` on this interval was independently checked in [INTEGER_INTERVAL_TENSOR_INDEPENDENT_AUDIT.md](INTEGER_INTERVAL_TENSOR_INDEPENDENT_AUDIT.md). Rotating every frame row by all `J^k`, `0<=k<n`, preserves its dual norm and integrality. The saved SOS consequently has degree `2d=484N^4+2`, and its cap supremum is at most `2Nn/(16d^2)<1` because `n<=N`.

The cyclic invariance is exact: the omitted last translate equals the first after sign reversal, and every summand is even. Over the reals, SOS vanishing forces every measurement to be an interval integer. The k=0 generating identity then forces every original coordinate to be an integer. Conversely all lattice points through B lie in the measurement intervals. This proves the exact cap-membership equality, not merely an implication for minimum words. Full real row rank bounds the entire zero set by `(2m+1)^N`; all those zeros are original lattice points, and the set contains the incumbent and a shortest nonzero word. Therefore unrestricted minimization over its nonzero zeros would solve the original SVP, but the construction does not perform that minimization.

The integral-Gram threshold `1<=q(x)<=T` correctly excludes zero. An unscaled rational Gram has no asserted unit energy gap. The SOS's value ideal need not be the unit ideal and is not used as such.

The circuit has `O(Nn(N+m))=O(N^6)` arithmetic operations, at most 2Nn ridge summands, and factorial denominators with `O(m log(m+1))` bits. Integer orbit-row acquisition and all coefficient/output heights are explicitly charged. Iterated multiplication by J has bit length polynomial in n and the written height of J. There is no full N-variable monomial expansion hidden in the claimed cost.

## Additional review: radical ideal and N+1 generators

The subsequently added section on the joint ideal also **passes**. The invertible rational substitution `y=Dx` turns its N independent equations into `f_m(y_i)=0`. Each univariate polynomial is split and square-free, so their quotient is exactly a finite product of copies of Q, one for each interval-grid tuple. Every ideal in a finite product of fields is a coordinate-factor ideal. Adjoining the remaining equations can therefore only delete factors: the resulting ideal is radical, and every complex point is already rational and real. The full-dual identity then forces integer original coordinates.

In this product algebra, every value of every additional equation is rational. The value of F_J is zero exactly when all those values are zero, because it is a sum of rational squares. Consequently the ideal generated there by F_J has exactly the same surviving factors as the ideal generated by all residual equations. Lifting through the quotient proves equality of the two polynomial ideals, so the N independent equations together with F_J are indeed an N+1-generator presentation of the entire radical ideal.

This does not say that the SOS alone defines that ideal over C; the saved text explicitly distinguishes its real-zero-set statement. Nor does the presentation acquire the potentially exponential list of field factors, a multiplication-table basis, or compact ideal-membership coefficients. Radicality and the absence of extraneous complex points leave the stated minimum-energy readout obligation intact. Nonsingularity of the supplied D, needed for this coordinate presentation, is an exact rational check and is already guaranteed by acquisition.

## Full-text review of finite-grid sketch and readout note

[FINITE_GRID_RADICALITY_AND_SKETCH_READOUT.md](FINITE_GRID_RADICALITY_AND_SKETCH_READOUT.md) also **passes** in its complete saved form. Its radical-quotient argument agrees with the preceding independent derivation.

For the sketch claim, choose any G-sphere of radius strictly between zero and the first lattice length, also below the cap radius. A linear identification with the ordinary sphere preserves antipodes. The compressed residual is continuous and odd; padding fewer than N real outputs to N-1 and applying the standard odd-map form of Borsuk--Ulam gives a zero on that sphere. I independently opened Michael Taylor's [Borsuk's Theorem, Corollary 1.3](https://mtaylor.web.unc.edu/wp-content/uploads/sites/16915/2021/11/borsuk.pdf), which states precisely the needed sphere-to-Euclidean-space result. The point is nonlattice and the original residual is nonzero there, so both zero-set preservation and a positive relative lower norm bound on the continuous residual image fail for such a sketch.

The dimension counts REAL scalar outputs, including all translates if they are restored. It is not a restriction on coefficient-norm JL, finite supplied evaluation lists, even SOS aggregation, or projection followed by exact fiber acquisition. The saved note makes all these distinctions correctly. It also explicitly allows JL preservation of declared small-support tensor spans.

The mixed-radix code is injective with coefficient bit length O(N log d). Its full-grid annihilating polynomial requires degree at least d^N, and its least-digit interpolation polynomial has d^(N-1) distinct zeros while taking value one at input one. Both numerical-degree lower bounds are correct and are not arithmetic-circuit lower bounds. They apply to the full grid; the canonical example realizing it is correctly identified as easy rather than a hard SVP family.

Finally, enumerating d^q assignments to q independent rows, then using exact integer linear algebra for each attainable lift and saturated kernel, is a valid quasipolynomial-size partial cover for polylogarithmic q and polynomial m. Its affine children retain their linear energy terms and ordinary dimension N-q. The saved note neither assumes those children preserve the ring action nor counts their minimization as already solved. The split-algebra spectral formulation likewise leaves its potentially exponential dimension explicitly charged.

## Scope of the positive result

The formerly supplied small-width frame is now acquired uniformly, with exact acceptance and polynomial numerical degree. The finite-locus representation can still encode up to `2^O(N log N)` lattice points. Neither the compact circuit, the strict norm margin, nor the exact symmetry supplies a quasipolynomial minimum-energy readout. The global exact-SVP objective remains open.
