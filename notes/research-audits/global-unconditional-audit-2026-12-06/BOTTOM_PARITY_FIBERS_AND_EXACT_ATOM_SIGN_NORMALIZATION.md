# Bottom parity fibers and exact atom-sign normalization

Constructive companion, 10 December 2026. Root requested an exact treatment of the bottom mod-two fibers, distinguishing full embeddings from image-address labels. The Socratic peer supplies the two torsor counts and coherent quotient; the proof auditor independently checked them and the indecomposable-source bound. This extends neither frozen common-action110 nor parity-glue119. No mathematical programs, tests, builds or publication changes are used.

## 1. The actual bottom fiber and the parity-only decoder

Let L=Z^N have positive integral unimodular Gram G. Let c>=3 be odd. Supply an abstract positive integral rank-N lattice K0 with Gram Q of determinant c^2, a physical matrix residue B0 modulo TWO, and, if a class-state fiber is intended, its full-row-rank HNF label T and a written tuple cutoff. The fiber consists of integer matrices B satisfying

    B^tGB=Q,   B=B0 modulo2,
    K=B Z^N=K_A for a valid index-c cyclic isotropic address,
    the tuple BT satisfies the supplied cutoff.             (1)

Use the same actual cyclicity/isotropy checks as the mod-four fiber theorem. Reject malformed data, including singular B0 modulo two and failed necessary metric congruence. The tuple cutoff is checked from T^tQT and is common to all embeddings. No unknown original minimum is an input.

We need a parity-only variant of the already proved parity-glue algorithm. For two written positive integral lattices with supplied short primal frames and a prescribed invertible map f0 modulo two, form their actual parity-glue lattice. Its complete ordinary atom decomposition reconstructs an isometry U'=f0 modulo two whenever one exists. Verify the resulting integer isometry exactly; every accepted witness is valid. This variant retains only the necessary MOD-TWO metric test and omits both the initial mod-four test and the final per-atom mod-four sign selection of the predecessor. It is a bounded witness-or-failure algorithm, not a unique-output oracle. On the complete-decomposition event it returns a witness exactly when one exists. The graph decomposition proof in the predecessor establishes this statement before any mod-four sign choice.

## 2. A disjoint union of embedding sign cubes

Enumerate the integral unimodular overlattices E of K0 with index c by the acquired discriminant group K0#/K0. Its order is c^2. The predecessor's elementary enumeration, normal forms and integrality tests give at most

    F=(c^2+1)^(1+floor(log_2(c^2)))=c^(O(log(2c)))          (2)

distinct candidates. For an acquired basis T_E of E in K0 coordinates, the residue B0 extends uniquely to f_E=B0 T_E modulo two, since c is odd. E and L are unimodular; their verified short-dual advice is actual short primal advice. Apply the parity-only decoder to each E, including every false trial. If a witness U_E:E->L is returned, put B_E=U_E T_E^-1, test the actual image/address conditions in(1), and retain E only when they pass.

The successful set of E is independent of the returned witness. Two isometries with the same prescribed parity differ on the left by Aut(L)[2]; these preserve L, its metric, and every image cyclicity/isotropy condition. On the joint completeness event all successful E appear. Let H be their number. If H=0, return an explicit empty flag.

Acquire the ordinary orthogonal atom decomposition L=orthogonal-sum L_j, j=1,...,r_L, with actual integral projections P_j. Because L is unimodular this is supplied by the proved ordinary algorithm. The principal-two automorphism group is exactly

    A_L=Aut(L)[2]
       ={ sum_j (-1)^(e_j) P_j : e in F2^(r_L) }.          (3)

Indeed the level-four lemma makes principal-two isometries commuting involutions; their integral orthogonal projectors form the Boolean algebra of ordinary summands. Thus every compatible embedding from a fixed successful E is h U_E, h in A_L, and its restricted physical matrix is h B_E. This is a free sign action and gives exactly 2^(r_L) embeddings per E.

Different E give DISJOINT embedding sets. A full matrix B determines E=B^-1 L as an actual over-lattice of K0. Therefore the total number of full embedding matrices in(1) is

    number of embeddings = H 2^(r_L).                    (4)

These are matrices, not image-address labels. Different embeddings can have the same image K, so(4) cannot yet be used as an address count.

There is a uniform positive-amplitude embedding-state circuit without sign enumeration. Choose a successful E uniformly and r_L independent Hadamard bits; compute h B_E. From this full B recover E=B^-1L, identify its index in the acquired list, then recover h=B T_E U_E^-1 and its signs using the nonzero projections P_j. This uncomputes the index and sign registers. All arithmetic has polynomial written-bit cost. Random witness choices merely permute the same positive-amplitude embedding set. The bounded witness-history cleanup lemma therefore removes the witness/decomposition histories up to its quantified error, provided all subcalls' completeness failures are charged. Empty and invalid branches use fixed flagged outputs.

## 3. The exact quotient by the source atom signs

Let r_0 be the number of ordinary orthogonal atoms of the SAME abstract K0. For a fixed physical image K appearing in(1), choose any compatible embedding B_K:K0->K. Every other compatible embedding onto that K has the unique form

    B_K h0,   h0 in A_0=Aut(K0)[2].                        (5)

To prove it, write h0=B_K^-1 B. It is an integral isometry of K0. Both physical matrices have residue B0 modulo two, and B_K is invertible modulo two because its determinant has absolute value c. Hence h0=I modulo two. The converse is immediate. The same principal-two/atom argument gives |A_0|=2^(r_0). This count depends on the fixed abstract Q, NOT on K, E or a chosen isometry witness.

Every nonempty ADDRESS fiber therefore contains exactly 2^(r_0) full embeddings. Combining with(4) gives the exact integer identity

    number of image addresses = H 2^(r_L-r_0).             (6)

This is the required multiplicity quotient. It does not assert that signs act freely on addresses; their stabilizers can be nontrivial. Nor does it identify an arbitrary nonuniform embedding superposition with a uniform address state.

The ordinary decomposition of K0 and its cost are acquired. If there is no integral unimodular overlattice, the fiber is already empty. Otherwise choose any such E, acquire a verified short primal frame in E of norm at most 12N, and multiply it by c. Since cE is contained in K0, this is an actual independent primal frame in K0 of norm at most 12Nc. The supplied-short-primal ordinary decomposition theorem then computes its atoms with bounded failure and numerical-c cost. A supplied short T-frame can be used instead when smaller. All coordinate heights retain a fixed polynomial exponent on the original/coarse-label height.

## 4. Coherent embedding-fiber unpreparation

The count(6) can be implemented, rather than merely used formally. Given a written image K, acquire one compatible B_K by the parity-only decoder. A short primal frame for K is the original frame multiplied by c; the preceding paragraph supplies one for K0. Every returned B_K is exactly verified. If the promised image fiber is nonempty, a witness is obtained with the stated completeness probability.

Use r_0 Hadamards and the acquired atom projections of K0 to prepare the positive uniform state

    |F_K> = 2^(-r_0/2) sum_(h0 in A_0) |B_K h0>.          (7)

The sign bits are recovered from B_K^-1 B and uncomputed, exactly as in Section2. Any other valid witness is B_K h1 for h1 in A_0, so it gives precisely the SAME state(7), including its positive phases. Thus the coherent witness-cleanup lemma applies uniformly with K retained as control. On invalid K use a flagged dummy state, never an unproved existence assumption. The preparation/inverse has a controlled operator-error bound on arbitrary entangled K inputs; there is no multiplication by the number of K or signs.

Compute the image HNF K from the uniform embedding state of Section2. Exact equal fiber size rewrites it as

    (number of addresses)^(-1/2) sum_K |K> |F_K>.

Apply the controlled inverse of the acquired(7) preparation. It clears the embedding register and leaves the PURE uniform address state. If the outer embedding preparation has vector error eta1 and the conditional fiber preparation has uniform operator error eta2, the final error is at most eta1+eta2, in addition to any separately allocated data-acquisition failures. The inverse is the inverse of the implemented finite circuit. No postselection, unknown normalization or enumeration of 2^N signs occurs.

Data acquisition and its failures can be cleaned consistently: conditional on complete ordinary decompositions and the complete successful-E list, every verified witness choice leads to the same positive target states. The bounded cleanup argument gives a delta+2sqrt(epsilon) error when the data failure probability is at most epsilon. The number of extension calls is bounded by(2), so their joint failure budget is explicitly allocated; the conditional K algorithm uses a uniform per-input bound instead of a union bound over all signs or addresses.

The total cost is conservatively exp(O(log^2(2N)+log^2(2c))) times a polynomial in written original/coarse-label height and inverse-error logarithms. Numerical c is charged in the discriminant enumeration and the K0 short-primal bound. Unlike the old per-neighbor unit-listing cost, this is not asserted to be polynomial in log c at arbitrary binary heights.

## 5. The indecomposable-source simplification

For original SVP one may first apply the proved ordinary decomposition to the unimodular L and work separately on its indecomposable components. Each is an actual integral unimodular lattice; the original minimum is the least component minimum, and coordinate transport and all component calls are charged. This is an acquired preprocessing, not a promised favorable source chart.

On an indecomposable component r_L=1. Consequently every successful E contributes only the TWO embeddings B_E and -B_E. The entire mod-two embedding fiber can therefore be explicitly listed in at most 2H candidates, verified, sorted and deduplicated; its image-address list is also explicit. In particular(6) gives number of addresses <= H <= F. The clean finite-list preparation of the predecessor then suffices without the implicit quotient circuit.

There is a useful independent bound on r_0 whenever this fiber is nonempty. Every ordinary atom of its image K has integral Gram determinant at least two: a determinant-one atom inside K contained in L would be a nonzero unimodular orthogonal summand of L, contradicting indecomposability because K has proper index c. Their determinants multiply to det K=c^2. Therefore

    2^(r_0)<=c^2.                                         (8)

This bounds the right sign cube polynomially in numerical c as well. It is not needed to enumerate the left two-element cubes. Neither the general quotient nor this simplification selects a minimum-bearing reflection: their input is a supplied actual or candidate coarse class label, and all its empty/false fibers remain priced.

## 6. Operative scope

The full parity-glue/mod-four/discriminant theorem is [parity glue isometry and discriminant fiber acquisition](PARITY_GLUE_ISOMETRY_AND_DISCRIMINANT_FIBER_ACQUISITION.md), historical private review SHA256 25cb3dc90df475cb93771475e2686ea89997f0a60fddaee6438de1c365466184. Its entire body was independently FULL-read; the parity-only variant in Section1 is stated explicitly rather than importing mod-four uniqueness at mod two. The bounded cleanup source is [coherent short advice cleanup and binary height neighbor costs](COHERENT_SHORT_ADVICE_CLEANUP_AND_BINARY_HEIGHT_NEIGHBOR_COSTS.md), historical private review SHA256 9d000c7c001aef8ab45d6158870986d854f4ecdabf45a772621d56c42f384e6c, including witness-independent positive-state cleanup and controlled unique-output errors. Ordinary decomposition from a short primal frame is proved in the parity-glue source; the earlier [low-modulus theorem](ORDINARY_SUMMANDS_OF_LOW_MODULUS_SUBLATTICES_AND_REFLECTION_INCIDENCE.md) is historical private review SHA256 c1821904779e36f51c3a79493001513112bed7da3811645cd8a635c0b5901e74. Complete prior primary/manuscript reviews are retained.

The new statements are the bottom parity witness composition, disjoint left embedding cubes, constant RIGHT address-fiber multiplicity, controlled quotient and indecomposable-source reduction. They supply actual finite-fiber normalization. No uniform winning-address mass, unknown projector, generic HSP oracle or unrestricted shortest-vector coverage follows from them alone.
