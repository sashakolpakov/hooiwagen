# Root-orbit extraction of coefficients from a supplied mixed equation

Analytical proof, 2026-12-09. All four full working-copy reviews PASS. Full final-copy reviews by root, proof auditor, Socratic peer and as-of/results auditor PASS; mathematics and citations are frozen. No implementation claim.

## 1. Original cap and exact isolation assumptions

Let K=Q(zeta_(2n)) have dyadic degree n>=4, let I be an actual fractional O_K-ideal, and let q be a positive rational invariant quadratic metric on I. Thus q(zeta^r x)=q(x). Put tau=sigma_(-3) and W(x)=x^3 tau(x). Multiplication by a root of unity fixes W exactly, because its multiplier is zeta^(3r-3r)=1. Any written conjugate tags Y_a(x)=sigma_a W(x) are fixed as well.

Supply an affine rational isolation form Q and a declared original cap C0 with the following TWO properties on all original words with q<=C0:

    0<Q(x)-q(x)<delta,                                    (1)
    Q is injective on those original words.

Here delta>0 is written rational. The published coarse-score/fine-code construction supplies these properties for EVERY random draw, with delta=Delta/8, where Delta is the original q-grade step. Its probability of a large first-word gap is irrelevant here. The homogeneous squared code generally identifies x with -x and does not satisfy the stated injectivity premise; it would give only n distinct orbit values and the corresponding smaller degree threshold.

Choose a written B with 0<=B<=C0. The source remains the entire original ideal: a requested congruence class need not be stable under all rotations and requires its own closed-orbit hypothesis. Zero is handled separately.

## 2. Pointwise coefficient extraction

Let a supplied NONZERO polynomial over K be written as

    F(T,Y)=sum_(j=0)^d A_j(Y) T^j,  A_d!=0.               (2)

For a particular nonzero original x, suppose more than d distinct values among Q(zeta^r x), 0<=r<2n, belong to a domain on which F(Q(z),Y(z)) is certified zero. Then

    A_j(Y(x))=0 for every j.                              (3)

Indeed all those rotations have the same tag tuple Y(x). The univariate polynomial F(T,Y(x)) has degree at most d and more than d distinct roots. It is therefore the zero polynomial, proving (3). This pointwise statement requires neither integrality of F nor an entire orbit in the certified domain.

No Vandermonde matrix is inverted. In particular, no separation between two distinct rational Q-values, reciprocal gap, subresultant coefficient bound, or unknown original point must be acquired to apply this implication to a certified cap.

## 3. An additive cap enlargement covers the complete original ball

Assume d<2n and that the supplied equation satisfies

    F(Q(z),Y(z))=0 for every nonzero z in I with Q(z)<=B+delta. (4)

Every nonzero x in I with q(x)<=B has 2n distinct rotations in the same original q-cap. By (1) they all satisfy Q<B+delta; by injectivity they have 2n distinct Q-values. Applying Section2 yields

    A_j(Y(x))=0 for all nonzero x in I with q(x)<=B.       (5)

One may choose the highest nonzero formal coefficient A_d directly from the written polynomial. No cap word is needed for this choice. More generally any nonzero A_j is valid, and all coefficients can be retained. If the chosen coefficient is a nonzero constant, (5) certifies that the nonzero original B-ball is empty.

The enlargement is additive delta, not a factor depending on d or n. For the affine code it is Delta/8, smaller than one original energy grade. It still has to be supplied by the equation certificate: vanishing only at the unique isolated Q-minimum does NOT imply (5). In that case a root orbit may contribute just one certified Q-value, and a polynomial of positive T-degree need not have zero coefficients there.

## 4. Complete supplied-W readout and all false proposals

In the single-tag case Y=W, select a nonzero A(Y) from (2). If it is nonconstant, factor this univariate polynomial over the written field K and retain its field roots. There are at most deg A distinct roots. Discard zero for nonzero-word search, since W(x)=0 if and only if x=0. For each other root use the existing exact, capped quartic-tag inverse, then check actual fractional-ideal membership and the ORIGINAL metric bound q<=B. Every nonzero word in that cap appears by (5); every returned word passes the original tests. There are at most 2n deg A physical candidates, because a nonzero attained W-value has exactly one root-of-unity orbit as its fibre.

Fractional input and false values do not require a new oracle. Clear the original ideal into O_K by an acquired integer multiplier a, transform a proposed value to a^4 W, and acquire a coefficient bound on ax from the inverse original Gram and the cap. The exact dyadic tag inverse charges the BIT length of that bound and of the proposed root; it either returns all bounded preimages or rejects. Original checks undo the scaling. Standard univariate number-field factorization and this inversion have polynomial bit cost in n, the numerical degree, the written input/equation/cap heights, with an absolute exponent on original input height. Root heights are polynomially bounded by those factorization parameters. The coefficient extraction itself is linear in the written polynomial representation and increases no coefficient height.

Thus a supplied equation satisfying (4) gives complete nonzero B-ball listing in the one-W case at polynomial cost in these parameters. A nonempty complete list determines a global original minimum by taking its least q-value: the global minimum is no larger than any listed word, so it lies inside the same completely listed cap. An empty list certifies emptiness through B. For several conjugate tags, (5) remains exact, but original-word recovery must invoke a separately priced reader for that written tag bank; this note does not supply a general multivariate zero-set solver.

## 5. Credit and exact remaining scope

The affine injective construction and its original cap/height contract are in [COARSE_SCORE_FINE_CODE_QUADRATIC_ISOLATION](COARSE_SCORE_FINE_CODE_QUADRATIC_ISOLATION.md). [ROTATION_INVARIANT_QUARTIC_TAG](../../ROTATION_INVARIANT_QUARTIC_TAG.md) supplies exact fractional-tag inversion after coordinate clearing, including every failed proposal. The single-tag supplied-polynomial composition also appears in [QUARTIC_TAG_UNIVARIATE_GAUSSIAN_PROCESSOR](QUARTIC_TAG_UNIVARIATE_GAUSSIAN_PROCESSOR.md). This note combines those interfaces with the elementary more-roots-than-degree argument. Root requested the pointwise and complete-cap distinction; the Socratic peer independently checked the coefficient-extraction implication.

The coefficients A_j need not be integer-valued on the original source, and this argument does not claim that they belong to the separately integral tag module. It also gives no continuous evaluation bound or passing norm certificate for them. It is a zero-set reduction from an ALREADY certified mixed equation, not acquisition of that equation or its cap enlargement. Genuine mixed Q/tag terms can still change coefficient arithmetic and can matter on a cap containing fewer than d+1 encoded rotations. No global minimum-hit or uniformly passing-support theorem is inferred.

All four full working-copy and full final-copy reviews PASS. Mathematical body and citations are frozen; mathematical execution and benchmarks are not part of this proof.
