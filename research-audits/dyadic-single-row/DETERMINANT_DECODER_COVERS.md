# The cost of complete covers by determinant-radius decoding cosets

Alexander Kolpakov

This is a counting corollary of the reverse Minkowski theorem. It addresses full-dimensional decoding cosets as well as lower-dimensional affine children; their indices may be arbitrary. It limits complete covers of the rounded-ray domain using the guaranteed determinant radius. It does not limit a menu selected only to contain one minimum, or a decoder that happens to return a larger radius. No Gaussian sampler is supplied or executed: the Gaussian is a counting measure in the proof.

## Statement

Let L have ordinary dimension N>=2, covolume det L, squared determinant scale g=(det L)^(2/N), and squared minimum mu. Set

    s=2^(1/N) sqrt(g),    tau_N=10(log N+2).

Here log is natural. Fix a squared search cap B>0 and a fixed decoding parameter gamma>1. Suppose

    B >= 4 s² tau_N² / gamma².                              (1)

Permit the following pieces, always restricting covered points to L minus zero:

* A real convex set disjoint from the open ball of squared radius B.
* A singleton.
* A coset a+K with a in L and any nonzero subgroup K<=L, of any rank. Write h for its real affine distance to zero. If h²<B, require

      nd_min(K) >= gamma sqrt(B-h²).                        (2)

The last condition is the sufficient certificate that the published B(a) guaranteed radius covers the inherited source cap after orthogonal projection to span K. When h²>=B, real exclusion already suffices. The least normalized determinant uses ALL nonzero sublattices in their spans, not just the total determinant or total index.

If a set of nonzero source points has at least delta normalized mass under D_{L,s}, any cover of it by these pieces needs at least

    (2 delta/3) exp(pi min(mu,B)/(2s²))                      (3)

pieces. In particular, the full strict image of the stated SVC compiler has delta>=1/4. For mu/g=Omega(N) and B/g=Omega(N), complete covers of that image require exponentially many pieces.

This is a restriction on a specified proof/search mechanism. It is not an unrestricted SVP lower bound.

## Gaussian bound for any decoding coset

Put d=nd_min(K), in length units. Every sublattice of K/d has covolume at least one. Regev and Stephens-Davidowitz prove that this condition implies rho_(1/tau_k)(K/d)<=3/2 in rank k, where tau_k=10(log k+2). Thus, by monotonicity,

    d >= sqrt(2) s tau_N  =>  rho_(sqrt(2)s)(K)<=3/2.         (4)

The theorem does not require K/d to have total covolume one. [Reverse Minkowski theorem, Theorem 1.2](https://annals.math.princeton.edu/2024/199-1/p01) · [Minimum normalized determinant definition](../../research_sources/formal-math/lattices/PaperDefs/Common/Lattices.lean)

Split an affine leaf by its real distance h. If h²>=B/2, its affine subspace is in an exterior halfspace at radius sqrt(B/2). Completing the Gaussian square and using shifted theta mass at most centered mass gives normalized probability at most exp(-pi B/(2s²)). This is the [existing halfspace argument](CONVEX_CERTIFICATE_COST.md).

Otherwise, (2) gives d>=gamma sqrt(B/2). Condition (1) implies (4). Every nonzero point of the coset has squared norm at least mu, so

    rho_s((a+K) minus zero)
      <= exp(-pi mu/(2s²)) rho_(sqrt(2)s)(a+K)
      <= (3/2) exp(-pi mu/(2s²)).                           (5)

The second inequality holds also in a proper affine subspace. Separate its perpendicular factor exp(-pi h²/(2s²)), then apply shifted-theta domination inside span K. Removing source zero is essential in the first inequality. Division by rho_s(L)>=1 preserves the displayed upper bound. A nonzero singleton satisfies an even smaller bound directly. Every allowed piece consequently has normalized mass at most (3/2)exp(-pi min(mu,B)/(2s²)). The union bound proves (3).

## Why the actual rounded image has sufficient mass

Poisson summation gives rho_s(L)>=s^N/det L=2. Hence the nonzero source mass is at least one half. Also

    E exp(pi ||X||²/(2s²))
      =rho_(sqrt(2)s)(L)/rho_s(L) <= 2^(N/2).

The mass outside squared radius Ns² is therefore at most exp(-(pi-log 2)N/2). The nonzero ball through Ns² has mass at least one half minus this quantity, which exceeds one quarter for N>=2.

The actual triangular compiler's strict rounded image contains every source word below squared norm (T(1-delta_comp)/2)². Its stated T is much larger than needed to include Ns² strictly: for the denominator-cleared Gram, Hadamard gives g<=H, whereas T=R^(5N+10), R=H^(N+2). Thus the finite Gaussian core above belongs to the actual integer image, not merely to a continuous relaxation. [Compiler](DIAGONAL_LOW_RANK_MINIMIZATION.md#an-exact-positive-definite-reduction) · [Exact strict-image coverage and integer hulls](ROUNDED_RAY_HULL_AUDIT.md)

## Scope and remaining selection problem

The published list decoder returns a complete ball through a reported radius at least nd_min/gamma; a trial is correct or reports failure, with success probability at least one half. Fixed-rank, fixed-gamma retries have expected quasipolynomial cost. Condition (2) uses that guaranteed radius as a sufficient certificate. It is NOT necessary for a particular execution to report a larger radius. Such successes are not ruled out by this argument. [Published theorem and definitions](../../research_sources/formal-math/lattices/PaperDefs/P01/PartTwo.lean)

The [earlier arbitrary-index guard theorem](AFFINE_GUARD_FLOORS.md) bounds a different mechanism based on low-rank projected floors. The present proof allows a whole marked coset to be decoded and makes no index bound. The [determinant-index construction](HN_DECODING_INDEX.md) already prices one suitable submodule; acquiring its useful translate is a separate cost.

Complete coverage here means coverage of the actual nonzero rounded image, or at least a subset of it with constant counting mass. It does not mean only the first shell or only the unknown affordable words. A few cosets containing a minimum can exist; the proof does not prevent finding them with additional information. Nonlinear energy filtering, a global aggregate over many pieces, better actual decoding radii, or a targeted winning-coset supplier require separate analysis. No such supplier for unrestricted inputs has been established in this audit.
