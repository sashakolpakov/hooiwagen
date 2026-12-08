# What the complete phase-change list gives target-class decoding

This audit uses the existing [class-relation construction](../../DYADIC_WITTPIC_CLASS_STATES.md), [allocation reduction](../../ALLOCATION_BRANCH_WIDTH.md), [height bound](../../CLASS_COFACTOR_HEIGHT.md), and [Fourier repricing](FOURIER_ALLOCATION_RELATION_LIST.md). Class labels and the structured decoders are prior repository results. No quantum lower bound or global SVP completion is claimed.

Write B=product_i {0,...,e_i}, Phi(a)=sum_i a_i g_i, Lambda=ker(Phi), and Delta=Lambda intersect (B-B). The finite class presentation already supplies an unrestricted solution a_0 of Phi(a_0)=t, or rejects t outside the generated subgroup. The remaining task is exactly (a_0+Lambda) intersect B. The Fourier list gives ALL of Delta in 2^O(K^2 log^2(2n)) times polynomial written cost when the positive profile has mean at most K. Deduplicate the principal fractional ideals and read their unique valuation differences; include zero.

## A complete quotient operation without target inversion

For any written a in B its entire class fiber is

    F(a)={a+z : z in Delta and a+z in B}.                (1)

Its cardinality m(a), least lexicographic representative, and every allocation in the fiber are acquired in O(|Delta|) polynomial-bit trials. This operation is complete even on noninjective boxes.

It gives an exact uniform sampler over the REACHABLE classes, represented by their least allocations. Draw a uniformly from B, accept with probability 1/m(a), and return that representative. Each reachable class contributes exactly 1/|B| per trial. If S classes are reachable, the expected number of trials is |B|/S <= |Delta|. Reciprocal acceptance uses an exact uniform integer in {1,...,m(a)}. Total expected work is O(|Delta|^2) times polynomial written cost. All rejected draws are charged. Each trial succeeds with probability at least 1/|Delta|, so O(|Delta| log(1/epsilon)) trials give failure at most epsilon; conditional on returning a representative, its distribution remains exactly uniform.

This removes multiplicity bias, but target probability remains 1/S, and S>=|B|/|Delta|. The existing split-fiber family can have exponentially many reachable classes at fixed K. This conclusion concerns the two explicit uniform proposal laws, not input-dependent RANSAC.

There is also an exact collision-count formula at the list cost. If m_h counts allocations of class h, then

    sum_h m_h^2 = sum_(z in Delta) product_i(e_i+1-|z_i|).       (2)

Each ordered pair is counted by its difference. The integer counts have polynomial bit length even for an exponential box. This does not determine the specific target count m_t.

Coherent fiber sorting can retain the canonical allocation label and clear a uniformly prepared within-fiber rank. It must not silently erase that allocation while retaining only its ordinary class coordinate: reconstructing the allocation from the class is the inversion under investigation. A label for a reached box is not an inverse oracle on every class-group element.

## The collision-hitting set is valid, but it does not decode

The root's proposed deterministic isolation has the following proof. Let P_i denote the chosen prime of a conjugate pair, w_i=log N(P_i), W=sum_i e_i w_i, and c=log(7/2)/8. Every nonzero z in Delta gives a nontrivial principal unitary ideal, so the existing height bound yields sum_i |z_i|w_i >= c n. With probabilities p_i=e_i w_i/W, the support of every such z has mass at least c n/W.

For any unhit sublist, averaging coordinate-incidence counts with p_i shows that some coordinate hits that fraction. Choosing the maximum count is exact integer arithmetic; logarithmic weights occur only in the proof. Greedy hits all M nonzero differences with at most 1+(W/(c n))log M coordinates, or all active coordinates if fewer. The empty list needs no pins. Since D divides the profile ideal, W <= (n/2)log K. The Fourier bound therefore gives O(1+K^2 log K log^2(2n)) pins and a quasipolynomial number of value assignments for polylogarithmic K. At K=1 the nonzero list is empty.

The guessed-value budget is explicit. Every oriented prime is odd and N(P_i)>=2n+1, because the residue of zeta has order 2n. Hence e_i<=n log K/(2 log(2n+1)). For s selected coordinates the number of slices is at most

    H <= (1+n log K/(2 log(2n+1)))^s.

For polylogarithmic K this is exp(O(K^2 log K log^3(2n))); outside that range retain the displayed formula and its log log K contribution. For fixed K the earlier Cohen-based coefficient-sphere list in SHORT_GALOIS_CLASS_RELATIONS has M=n^O_K(1). This sharpens the count to O_K(log n) pins and exp(O_K(log^2 n)) slices. These are compositions of existing height/list bounds with greedy set cover; no novelty claim about set cover is intended. The source height constant is also recorded in [Ishak--Mossinghoff--Pinner--Wiles, p. 3](https://www.math.ksu.edu/about/personal/pinner/RevisedAmoroso.pdf).

Each resulting slice is injective under Phi: any equal-class pair would give a nonzero listed difference vanishing at all selected coordinates. This is exact, but it is not an affine radius-decoding guarantee. Arbitrary coordinate pins need not preserve Galois invariance. Absence of differences in a box does not provide the minimum normalized subdeterminant needed by the published marked radius decoder. Existing Galois-component tests explicitly retain these conditions.

An enlarged list needs its own cost. An envelope D^a uses u=alpha^a w, with Fourier energy av(alpha^a), NOT K^a: Jensen has the reverse direction. The elementary bound is av(alpha^a)<=n^(a-1)K^a. Cohen improves this at fixed K, but the bound may still grow exponentially in a. Enlarging to a dimension-dependent decoding radius is not a free consequence of the original list.

## Hidden subgroup and hidden shift scope

An HSP for the unrestricted homomorphism on integer exponent vectors recovers Lambda, already available. An unrestricted shift supplies a_0 modulo Lambda; intersection with B remains.

Treating B as product_i Z/(e_i+1) gives a class homomorphism exactly when (e_i+1)g_i=0 for every i. Otherwise wrapping a coordinate changes the class label. An injective slice does not remove this boundary defect. If these equalities DO hold, Smith form solves the whole box after class acquisition, because every residue tuple is allowed. This is an exact easy regime, not a property proved for arbitrary norm allocations.

Even a separately justified cyclic hidden-shift reduction would require its actual parameter priced. Kuperberg's stated time exp(O(sqrt(log |H|))) is not quasipolynomial in n when log |H| has order n log n. His newer infinite-group paper still describes a stretched-exponential hidden-shift route. These are upper bounds, not impossibility results. [Kuperberg 2013](https://arxiv.org/abs/1112.3333), [Kuperberg 2025](https://arxiv.org/abs/2507.18499).

An optimal-measurement claim must also charge implementation. Bacon, Childs and van Dam connect implementation of their dihedral measurement to sampling subset-sum solutions; their result is not a generic polynomial-time bounded-preimage oracle. [Primary paper](https://arxiv.org/abs/quant-ph/0501044).

The constructive open step is specific: an input-class-guided inverse for the injective slices, or another arithmetic operation that avoids them. Existing [narrow character lifts](../../SIGNED_CLASS_BOX_COORDINATES.md), [successive differences](../../SPLIT_FIBER_CLASS_DECODING.md), bounded class-overlap trees, and [cofactor-root-below-two completion](../../DYADIC_NORM_COMPLETION.md) are actual sufficient algorithms with measured conditions. Their uniform coverage above that threshold remains unproved.

A subsequent constructive branch is now available: [known-hole class-box decoding](KNOWN_HOLE_CLASS_BOX_DECODER.md) recovers targets when the injective box has an affordable defect |H|-|B| and each digit length is coprime to its charge order. The condition on orders is automatic for binary/dyadic digits in the odd dyadic class group. A compact Fourier formula acquires the hole list with bounded quantum error; it does not erase an allocation register by assuming its inverse. Sparse cyclic integration then recovers every digit from that same list. The defect is explicitly charged and no uniform small-defect theorem is asserted.

No experiment, optimizer, or frozen source was rerun or changed.
