# Exact quartic-tag subfield pullback and a measured minimal-field gate

Analytical audit, 2026-12-09. Root, proof auditor, Socratic peer and results auditor completed full working-copy and final-source reviews through (6), Sections 1–5: all PASS. The quartic inverse and one-generator quotient-to-line mechanism are inherited. This gives an exact simultaneous-subfield composition and a linear-algebra gate on already certified tag relations. It does not acquire adequate relations uniformly. No mathematical execution is used.

## 1. Supplied data and prior overlap

Let n>=4 be dyadic, K=Q(zeta_(2n)), R=O_K, tau(zeta)=zeta^(-3), and W(x)=x^3 tau(x). Supply a nonzero fractional R-ideal I in ordinary rational coordinates, its ORIGINAL positive rational Gram and word map, and a rational cap B>=0. The usual invariant trace metric is included; the readout does not require any Galois automorphism to preserve that metric.

Supply b in K^* and an actual subfield E of K by a rational basis, or by its subgroup H=Gal(K/E). Set e=[E:Q]. Input field data are checked exactly: a claimed basis must contain1 and be closed under multiplication, or a supplied subgroup must be a subgroup of the explicit Galois group. A finite unital rational subalgebra of the field K is a field. All such checks have polynomial written cost. Zero b can instead be treated directly, since W(x)=0 implies x=0.

The root-level [ROTATION_INVARIANT_QUARTIC_TAG.md](../../ROTATION_INVARIANT_QUARTIC_TAG.md) already gives deterministic polynomial-bit inversion of EVERY supplied exact fractional W-value, with all rejected values charged and at most2n roots. It needs no preimage cap and uses no integer/ideal factorization. [GAUSSIAN_RESIDUE_SELECTOR.md](../../GAUSSIAN_RESIDUE_SELECTOR.md), subsection "A fixed Gaussian prime and a classical line cut", already inverts a supplied exact value of W(gamma(x)/x), solves gamma(x)=delta x, and intersects the resulting fixed-field lines with the original lattice. The present proof removes its local-reading stage because bE directly supplies exact quotient values, and combines at most two generators for an arbitrary supplied subfield. It is not a new quartic inverse.

## 2. Exact pullback of a scaled subfield

Enumerate the explicit group G=Gal(K/Q) and acquire H by testing which automorphisms fix the supplied E basis. Every subgroup of G=C_2 times C_(n/2) has at most two generators. Enumeration of pairs and their generated subgroups therefore finds sigma_1,...,sigma_r with r<=2 in polynomial time. When E=K, use r=0 and the single subspace K.

For each generator invert the exact fractional tag

    W(delta_j)=sigma_j(b)/b.                            (1)

The prior inverse either rejects it or returns its complete set D_j of at most2n nonzero roots in K. For every tuple in product_j D_j acquire by rational linear algebra

    L_delta={x in K:sigma_j(x)=delta_j x for every j}.    (2)

Each nonzero L_delta is one E-line. Indeed, the ratio of two nonzero solutions is fixed by every generator of H, and conversely multiplication of a solution by E preserves every equation. Inconsistent cocycles need no separate assumption: their common kernel is zero and is discarded. There are at most(2n)^r<=(2n)^2 proposed subspaces.

The resulting locus equality is exact:

    {x in K:W(x) in bE}={0} union union_(L_delta!=0) L_delta.
                                                               (3)

For a nonzero x on the left, delta_j=sigma_j(x)/x satisfies(1), because G is abelian and W commutes with every automorphism; it therefore occurs in the complete inverse list and x lies in(2). Conversely a nonzero x in(2) satisfies sigma_j(W(x))/W(x)=W(delta_j)=sigma_j(b)/b. Thus W(x)/b is fixed by H and belongs to E. In particular the lines contain no extraneous nonzero points relative to this scaled-field condition. This also covers subfields not containing i, including totally real ones.

## 3. Actual intersections, optimization and all failures

Intersect every retained rational subspace with the ORIGINAL I by integer normal forms. Its ordinary rank is e, since I is full in K. Restrict the original rational Gram to that basis and retain the original word map. No free generator of I, ideal descent of its metric, or Galois similarity is assumed.

Exact ordinary SVP on these intersections returns the smallest nonzero original word satisfying W(x) in bE, if one exists. For a requested original congruence class, compute each actual affine intersection; use exact CVP to zero when the coset does not contain zero and SVP when it does. Empty affine intersections are rejected explicitly. The total cost is

    2^O(e) poly(n,beta),                                (4)

where beta is ORIGINAL written height of I, its metric/map, B, b and E. The polynomial includes every(2n)^r tuple, failed exact tag inverse, zero kernel, duplicate removal and original check. Exact SVP/CVP may alternatively use a conservative e^O(e) bound. Both are quasipolynomial for e polylogarithmic in n.

The bit bound holds on false inputs as well. The old fractional-tag inverse supplies polynomial bounds from the written nonzero tag itself: clear its denominator, use an integral field norm to bound a universal preimage denominator, and bound coefficients through the invertible3+tau logarithm operator before finite dyadic lifting. Thus every returned delta_j has polynomial written height without assuming a target exists. Ratios sigma_j(b)/b, rational kernels, actual intersections and restricted Grams preserve polynomial heights with an absolute original-beta exponent. No unbounded ideal power or guessed coefficient box is formed.

For unrestricted original search, if the input condition is CERTIFIED for every original B-word, then completed calls give an exact original nonzero B-ball decision. When a word is found through B, minimizing over all line minima gives a GLOBAL original minimum: every actual minimum has energy<=B and lies in the cover. If no line has a nonzero word through B, the original nonzero B-ball is empty. In the requested-class branch the same argument gives minimum/decision within that class; a global-minimum claim additionally requires that the class contain one. Without the certification, the operation optimizes only the subset in(3); failure is not an original empty-ball certificate. A failed or unfinished arithmetic/lattice call never certifies emptiness. Complete listing of an arbitrary binary-radius ball is not claimed.

## 4. Acquire the smallest field allowed by a certified linear tag space

Suppose acquired homogeneous LINEAR relations on the rational coordinates of W certify that every capped tag lies in a known rational subspace U of K. Gaussian-linear relations are included by realification. The validity certificate comes from the separately priced coefficient search; arbitrary fitted relations are not assumed valid. The linear part of a written polynomial relation span can be extracted by exact coefficient intersection. This is different from finding all linear consequences of an unrestricted polynomial ideal, for which no cost is hidden here.

If U=0, W(x)=0 excludes every nonzero original B-word. Otherwise take a nonzero basis element b of U, and for a rational basis u_1,...,u_m of U compute

    H_U={sigma in G:sigma(u_j/b)=u_j/b for every j},
    E_U=Fix(H_U).                                      (5)

Enumerating G, exact divisions and rational kernels acquire these objects in polynomial written time. Galois correspondence identifies E_U with Q(u_1/b,...,u_m/b). Therefore U subset bE_U, and(1)--(4) apply without searching for an unknown scale or a torus point. The chosen b need not itself be an attained tag.

This field is minimal among ALL scaled-field containments of the full acquired U. If U subset cF for some c in K^* and subfield F, then b in cF and every u_j/b belongs to F, so E_U subset F. Conversely U subset bE_U already holds. Consequently

    min{[F:Q]:U subset cF for some c!=0}=[E_U:Q].         (6)

The result does not depend on the chosen nonzero b. It gives an exact measured gate: if[ E_U:Q ] is polylogarithmic, the original covered-cap decision/optimization is quasipolynomial. If E_U=K, this scaled-field gate supplies no dimension reduction. A small rational dimension of U by itself does not force a small E_U; two elements can have a quotient generating K. Nonlinear equations may provide another gate, but that is a separate operation.

All intermediate heights are polynomial in the written relation bank and original source. Computing H_U avoids repeated algebraic field-generation products; its fixed field is acquired by rational equations sigma(z)=z. Thus there is no recursive field-height or compositum cost inside(5).

## 5. Proper fields, recursive heights and the remaining acquisition obligation

For a proper E of large degree, the operation acquires lower-dimensional original lattice instances, not an affordable complete solver. A conductor/rank recursion requires appropriate child-field hypotheses, a successful covering condition at every reached node, and a charge for all child calls. Arbitrary subfields can be real, so one cannot silently reuse a CM-only child theorem.

The original-coordinate height refresh from [QUARTIC_CONDUCTOR_PLANES.md](../../QUARTIC_CONDUCTOR_PLANES.md) applies to these subspaces as well. Clear the ORIGINAL I into an integral chart and obtain from its inverse Gram and B a coefficient bound H_0 for every capped word. If an E-line contains such a word x, the vectors x Tr_(K/E)(zeta^j) span it. Each trace has power coefficients bounded by n, so these spanning vectors have coefficients bounded by n^2 H_0. Selecting e independent ones and applying the ratio-of-minors formula bounds the canonical rational echelon basis by a polynomial bit height in n and log H_0. Reject a candidate exceeding that bound; no covered capped line is lost. Recompute intersections against the original lattice at every stage, rather than recursively transporting ever-larger bases. This prices height refresh, not the number or success of recursive branches.

One concrete route to(5) is to aggregate certified sparse linear tag relations, compute their common rational kernel U, and test its minimal field. The new local quartic value conductor or exact Newton value module alone does not force U to have a small minimal field. Nor does the polynomial inverse-fibre width bound the number of attained tag values. The remaining uniform obligation is an input-derived relation/acquisition or alternative branch that reaches adequate cap and produces an affordable measured field, with all failures charged.

Prior credit: [ROTATION_INVARIANT_QUARTIC_TAG.md](../../ROTATION_INVARIANT_QUARTIC_TAG.md) supplies exact fractional inversion; [GAUSSIAN_RESIDUE_SELECTOR.md](../../GAUSSIAN_RESIDUE_SELECTOR.md) supplies the single-quotient fixed-field-line mechanism; [SMALL_TAP_BINOMIAL_LINE_COVERS.md](SMALL_TAP_BINOMIAL_LINE_COVERS.md) supplies the actual original-metric intersection and optimization contract; [QUARTIC_CONDUCTOR_PLANES.md](../../QUARTIC_CONDUCTOR_PLANES.md) supplies cap-based original-coordinate height refresh. The present exact locus and minimal-field statements are proved above. This note introduces no new global acquisition or unconditional exact-SVP claim.

Review record: root, proof auditor, Socratic peer and results auditor completed full working-copy and final-source analytical reviews through (6), Sections 1–5: all PASS, including the unrestricted-versus-requested-class distinction. Final metadata was updated only after those complete reviews; no mathematical body changed. No mathematical execution is used.
