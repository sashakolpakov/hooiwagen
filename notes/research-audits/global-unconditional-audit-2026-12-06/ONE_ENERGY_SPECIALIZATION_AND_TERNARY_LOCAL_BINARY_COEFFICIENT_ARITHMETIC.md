# One energy, exact readings, and local binary coefficient arithmetic at three

Analytical theorem, 10 December 2026. Root proposed extending the raw mixed-bank residue argument through the actual affine reading fiber. The proof auditor independently checked the restricted quadratic rank, regular-point count, lifting and specialization. No mathematical programs, tests, builds, numerical fixtures or publication edits were used.

## 1. Actual source and the local conclusion

Let `n>=8` be dyadic, `K=Q(zeta_(2n))`, `R=Z[zeta_(2n)]`, `gamma(zeta)=zeta^5`, and `Q=3^(n/2)`. Let `L subset K^r` be a full projective R-module of ordinary rank `N=nr`. Supply its actual ordinary basis and an original positive quadratic form `q(x)=x^t Gx`, where G is integral and nonsingular modulo three. No freeness or unimodularity away from three is required.

Let `C=c+Lambda subset L`, with ordinary index `[L:Lambda]=3^t`. Supply k independent integral scalar readings `z:L->Z^k` and an ATTAINED exact label a on C. Acquire an actual point x0 and the exact direction

    A={x in C:z(x)=a}=x0+M,
    M=Lambda intersect ker_Z(z).                         (1)

The representative x0 need not be short. Fix an integer B. Suppose

    N-2(k+t)>=3,       h * 3^(k+t+2) < Q.                 (2)

Let `F(U,V,T,Z)` be any finite polynomial over K, where U,V each have r coordinates, T is one scalar energy variable and Z has k scalar reading coordinates. Assume its actual values

    F(x,gamma(x),q(x),z(x)) belong to R for every x in A.

After specializing `T=B,Z=a`, let `P(U,V)=F(U,V,B,a)` have total degree at most h in U,V. The conclusion is that P has NO new coefficient poles at either prime over three, after normalizing by actual local bases of L and gamma(L). In particular `P(y,gamma(y))` is integral at these primes for every y in the whole L, not only points of A at grade B. The zero polynomial is included without any useful-equation inference.

There is no bound on the finite radial or reading degree of F in this statement. It does not identify the global specialized coefficient image, the complete dual of a finite physical shell, or coefficients at primes other than three.

## 2. The actual linear fiber and its restricted quadratic rank

Put `M0=ker_Z(z)` in L. This is saturated, of rank N-k, whether or not the written readings have jointly primitive image. The natural injection `M0/(M0 intersect Lambda) -> L/Lambda` shows

    [M0:M]<=3^t.

Because M0 is saturated in L, `M0/3M0` injects into `L/3L`. The image `W=(M+3L)/3L` therefore has dimension m with

    m>=N-k-t.                                            (3)

This uses the ACTUAL integer intersection M; it does not replace M by its saturation or discard deeper powers of three. The bilinear form of q on `L/3L` is nondegenerate. The radical of its restriction to W is `W intersect W^perp`, whose dimension is at most N-m. Hence

    rank(q restricted to W)>=2m-N>=N-2(k+t)>=3.           (4)

The same rank applies to the quadratic part on the affine residue space x0+W. Its linear terms and constant are retained.

## 3. Many regular residue points, all lift inside the exact fiber

A quadratic space over F3 whose rank is at least three contains a nondegenerate hyperbolic plane. One elementary verification is to diagonalize a nondegenerate three-dimensional subspace: its nonzero diagonal coefficients are +/-1. If both signs occur, two coordinates give an isotropic vector; if all signs agree, (1,1,1) does. In a nondegenerate space such an isotropic vector extends to a hyperbolic plane.

Split that plane from W. Complete the square in its two coordinates, retaining all other variables. The equation `q(x)=B mod3` on x0+W then has the form `XY=b` for each assignment of its other m-2 coordinates. If b is nonzero, there are two pairs and both have nonzero plane gradient. If b is zero, four of the five pairs have nonzero plane gradient. Thus the number of distinct residue points at grade B with nonzero derivative ALONG W is at least

    2 * 3^(m-2) >= 3^(N-k-t-2).                          (5)

Every such point is represented by an actual element of x0+M. Its nonzero restricted derivative is a unit in some integral M-direction. Holding all other M-coordinates fixed, successive one-variable Hensel corrections solve `q(x)=B` exactly over Z3 in that direction: a correction by 3^j times the unit derivative solves the next digit. They preserve the residue point, the exact readings z=a, and membership in `x0+M tensor Z3`, including every deeper Lambda constraint. No global integer point at grade B is inferred from these local points.

## 4. Primitive reduction after specialization

There are two unramified primes P0 and bar(P0) over three, both of residue degree n/2. Gamma exchanges them. Choose actual local bases `B_P0,B_barP0` of L. Normalizing `(x,gamma(x))` by `(B_P0^(-1),gamma(B_barP0)^(-1))` identifies `L/3L` with `F_Q^(2r)`, up to an invertible Frobenius on the second factor. This is the paired-coordinate map of the raw mixed-bank theorem. In particular all distinct points counted in (5) remain distinct in these 2r coordinates.

Substitute these bases into P. If a normalized coefficient had negative P0-valuation, scale by the inverse of its minimum power of three. The result has integral coefficients and a NONZERO reduction of total degree at most h. The specialized values on the exact local points of Section 3 are integral before scaling: they are limits of values of F on A, and q=B,z=a there. After the primitive scaling they vanish modulo P0. Thus the reduced polynomial vanishes at every point in (5).

The elementary multivariate polynomial zero bound gives at most `h Q^(2r-1)` zeros for a nonzero degree-h polynomial on `F_Q^(2r)`. But (2) makes this strictly less than `Q^(2r)/3^(k+t+2)=3^(N-k-t-2)`. This contradicts (5). The same argument at bar(P0) proves the asserted local coefficient integrality. The case of a nonzero constant also follows, with zero possible roots.

The proof also applies when F is integral only on a NONEMPTY unbounded energy-congruence subset `{x in A:q(x)=B mod m0}` for a written positive integer m0. Every exact local q=B point above is in its three-adic closure. To see this, write the actual A-coordinates, approximate the local point to sufficiently many three-adic digits, and match an acquired residue witness modulo the prime-to-three part of m0. Integer CRT gives simultaneous coordinates; the integral quadratic preserves the required congruence. Thus arbitrary finite energy precision does not evade the local conclusion. The existence of that ordinary residue witness, or the source's nonemptiness, remains an explicit premise.

## 5. Acquisition interface, costs, and what remains open

Integer normal forms acquire (1), its attained-label test and actual basis with polynomial written height. The rank and finite-field calculations in (3)-(4) have polynomial cost; Q has only O(n) bits, and (2) is an exact binary-size comparison. The proof does not enumerate the exponentially many points in (5), or output their integer grade-B representatives. Its Hensel argument proves a local coefficient restriction, not a new shell-preparation algorithm.

The published [FACTOR_FREE_ONE_QUADRATIC_VALUE_MODULE_ACQUISITION.md](FACTOR_FREE_ONE_QUADRATIC_VALUE_MODULE_ACQUISITION.md), SHA256 `03ce0a26658cafa36b9b9c129a32ec9cdac0838978b86567f60c18ff4b17f303`, was freshly read in FULL. It supplies actual whole-affine and single-prime residue value modules for one original quadratic and additive K-readings, with numerical degree and written downward closure charged. The published [EXACT_COARSE_SCORE_AFFINE_SOURCE_VALUE_ACQUISITION.md](EXACT_COARSE_SCORE_AFFINE_SOURCE_VALUE_ACQUISITION.md), SHA256 `df78260e97a04bc7570681843e1de37c227fe875cfc1104fc4b13345c8d6a57f`, was also freshly read in FULL. Its exact-score identity quotient and subsequent sphere-image operation already distinguish the actual finite image of an integral lift from the complete occupied-shell coefficient lattice. Neither source gives a free cap module. Additional scalar labels, branches, output height and the full closure remain priced by those operations.

The paired-prime and local-projective normalization is retained from [TERNARY_AFFINE_SOURCES_AND_EXACT_BINARY_MIXED_COEFFICIENT_ARITHMETIC.md](TERNARY_AFFINE_SOURCES_AND_EXACT_BINARY_MIXED_COEFFICIENT_ARITHMETIC.md), SHA256 `6f2922dab80be8106f0fc29262420269670b14d29fe45ff1bc6285ecb7f55fc0`, whose complete saved proof was independently reviewed. No modular shell-occupancy theorem is used here.

Consequently adding one energy variable, exact scalar readings and finite energy congruences cannot create new normalized THREE-local poles in a low-degree specialized raw mixed polynomial under (2). Divisions at other primes, changed reference geometry, a different bank, or the actual finite-shell dual remain possible. This is a precise local restriction on this specialization operation; it does not supply a passing equation, acquire a minimum, or exclude a cap-specific positive mechanism.

Reviewed private precursor: SHA256 `2c1b560a8b75e2dbff2d4e6d5ab41c592b0327f9df69578cc593303ee0af5671`. This repository copy changes only publication metadata and citations. Private-source hashes identify the reviewed snapshots; linked repository copies may include their recorded publication changes.
