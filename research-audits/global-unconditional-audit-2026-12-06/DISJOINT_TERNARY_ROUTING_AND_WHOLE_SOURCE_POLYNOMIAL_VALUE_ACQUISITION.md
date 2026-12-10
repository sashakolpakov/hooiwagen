# Exact polynomial arithmetic on disjoint ternary routes

Analytical composition, 10 December 2026. The four-neighbor cover already retains every original minimum and permits deterministic reversible routing. This companion acquires the ACTUAL arithmetic of each disjoint routed source, including its nonzero tests, by a bounded finite quotient and the published whole-affine translation theorem. The acquired value module is uncapped. No supplied minimum, numerical experiment, source edit or publication change is used.

## 1. The exact disjoint source behind a path

Use the frozen four-neighbor construction on the positive integral unimodular original lattice L of ordinary dimension N divisible by8. A depth-d path p has unimodular physical neighbors T_0=L,...,T_d and retained lattice Lambda_p=intersection_i T_i, with

    [L:Lambda_p]=[T_d:Lambda_p]=3^e,       0<=e<=d.       (1)

Fix an order on the four lines of every chosen isotropic plane H_i. Route a word to the unique kernel line when its functional B(x,.) on H_i is nonzero, and to the first line when that functional is zero. Membership in Lambda_p already imposes the zero equation for each selected line. At a node where the selected line is not the first, choose any written h_i in H_i outside that line. Its additional condition is exactly B(x,h_i)!=0 mod3. At a first-line node no extra condition is needed.

Lift each such h_i to the corresponding parent lattice T_(i-1). For x in Lambda_p, the value B(x,h_i) is an INTEGER because both x and h_i belong to that integral parent lattice. Thus, in an actual ordinary basis of Lambda_p, the entire deterministic path is described by at most d integral linear readings r_i and

    S_p={x in Lambda_p:r_i(x)!=0 mod3 for every recorded i}.       (2)

All earlier conditions are restricted to the FINAL lattice Lambda_p; no rational reading is reduced modulo three before its integrality is established. The S_p are pairwise disjoint and their union is L. Hence every original word, its physical grade and every original minimum occur on exactly one route. This is stronger than summing the overlapping homogeneous neighbors, whose multiplicities are not one.

## 2. A small actual quotient, including empty routes

Acquire the F3-linear image A_p of r=(r_i) on Lambda_p and its actual integer kernel

    K_p={x in Lambda_p:r_i(x)=0 mod3 for all i}.

Write rho=dim_F3 A_p<=d. Then Lambda_p/K_p is exactly A_p and has size3^rho. Enumerate this IMAGE, not an ambient original-coordinate residue grid. Retain precisely its vectors all of whose tested coordinates are nonzero. HNF/Smith lifting provides one actual a_z in Lambda_p for each retained vector. Thus

    S_p = disjoint_union_(z in A_p, all z_i!=0) (a_z+K_p),
    number of cosets <=3^d,
    [L:K_p]=3^(e+rho)<=3^(2d).                            (3)

With no tests, A_p has one element and (2) is Lambda_p. If no image vector passes, S_p is empty; this is an exact finite-field decision. Every tested and empty branch is charged. A representative need not be short or inside any energy cap.

All data have polynomial height in N,d and the original beta. The predecessor resets each T_i in original coordinates to O(iN)-bit rational bases and Lambda_p to O(d)-bit HNF. The restricted integer readings therefore have beta+poly(N,d) bits. The index bound (3) gives O(d)-bit HNF entries for K_p and polynomial-height actual lifts a_z. There is no exponent of beta iterated with the depth. The complete explicit route/coset portfolio costs at most12^d times polynomial(N,d,beta), before the feature bank is processed.

## 3. Complete polynomial value modules on the whole routed source

For field-valued features, supply the original written chart L subset K^r with K=Q(zeta_(2n)), O=Z[zeta_(2n)], dyadic n>=4. Supply ell additive Q-linear readings L_j:K^r->K and requested monomials product_j L_j(x)^v_j of numerical total degree at most D. Galois readings are allowed. Let M be the size of their WRITTEN coordinatewise downward closure. The source lattices K_p need not be O-modules. Sparse requested width alone does not bound M; an added energy polynomial or mixed tensor feature must pay its actual translation closure or a separately justified acquisition theorem.

Choose one positive integer c clearing the reading denominators on the ORIGINAL integral basis of L. This c works for every a_z and every basis vector of K_p, because they all lie in L. No product of branch denominators is needed. Apply the published ADDITIVE_TRANSLATION_POLYNOMIAL_VALUE_ACQUISITION theorem to each actual affine source a_z+K_p, using the integral feature vector

    Phi(x)=(product_j (c L_j(x))^w_j)_(w in the closure).

That theorem deterministically acquires the COMPLETE ordinary value module V_(p,z)=span_Z{Phi(x):x in a_z+K_p}, with actual source-point generators, in polynomial(n,r,N,ell,M,D+1,beta_p) bit time. It includes all failed translation offers and fixed-original-height normal-form costs. Sum these actual modules by HNF to obtain

    V_p = sum_z V_(p,z) = span_Z{Phi(x):x in S_p}.         (4)

Undo the exact column scalings c^(-|w|), project to the requested columns and apply any supplied rational output map at its written height. These are actual images, not saturations. Taking the O-span and normalized-trace dual intersections gives the complete O-valued coefficient answer. If the rational function image has identities, return their full K-space and a finite coefficient lattice modulo them, with the exact lifting section, as in the predecessor; a coefficient set containing a nonzero K-space of identities is not a finite lattice.

Combining (3)-(4) gives the conservative complete cost

    12^d poly(n,r,N,d,ell,M,D+1,beta),                    (5)

with an absolute original-height exponent. Written field/chart, reading and output-map heights are included in beta; intermediate heights have the predecessor's polynomial dependence on the charged numerical degree and closure. Thus d=O(log^2 N) and quasipolynomial numerical M,D give a general quasipolynomial acquisition when the remaining written dimensions n,r,ell are polynomially bounded in N. A strict log-squared exponent requires the corresponding explicit parameter bounds. Tensor powers do not have free dimension or free degree here. Whole-ideal sparse-character acquisition is not substituted on these ordinary non-O-stable sources.

The actual generating words in (4) may exceed the cap. In particular this operation does NOT acquire span_Z{Phi(x):x in S_p, q(x)=B}, its coefficient dual, or an occupied minimum-bearing list. The true cap module is a submodule of (4), so its coefficient arithmetic can be larger; equality requires additional evidence. Routing preserves every original minimum, and (4) gives exact integrality on its entire route. A useful passing equation and its original-word reader remain separate requirements.

## 4. Two exact checks on what disjointization alone changes

At one level, every nonfirst route is S=M_l minus K, where K is the simultaneous kernel of the two plane readings and [M_l:K]=3. Choose an actual v in M_l with nonzero remaining reading. Then S=(v+K) union (-v+K). Its integer difference span is K+Z(2v)=M_l, since 3v is in K. Its integer affine hull is v+M_l=M_l. Consequently the COMPLETE ordinary affine-linear integer-valued bank on this disjoint source is exactly the same bank as on M_l. This statement also holds for additive affine functions with values in O. It does not assert the same equality for nonlinear banks or deeper routes.

For every component K_p in (3), its Gram in the original metric is integral with determinant3^(2(e+rho)). Its bilinear content c_p satisfies

    c_p^N divides 3^(2(e+rho)),
    c_p=1 if 4d<N.                                      (6)

The direct integral-dual decoder on a_z+K_p uses target -a_z and primitive metric Gram(K_p)/c_p. To cover the full physical ball q(x)<=B through this particular call requires B<=c_p. Thus at depths4d<N the direct translated radius-one test still has squared radius one, even after the disjoint source is fully acquired. This is a statement about that actual direction lattice and physical decoder. It does not exclude different affine references, a changed compatible metric, nonlinear equations, cap-specific arithmetic or a compact processor using more than the direct ball list.

## 5. A genuine selected-feature gain, with its original fibers retained

There is a positive arithmetic control inside the same selector construction. Extend the two independent mod3 plane-reading rows on L to an invertible matrix over F3. Gaussian elimination expresses this matrix as elementary, permutation and sign operations; lift these operations to integer unimodular matrices. The resulting first two integer readings z_1,z_2 have the original mod3 values and the joint map z:L->Z^2 is SURJECTIVE. The number and height of the elementary operations are polynomial in N. The nine exact selector vectors a in F3^2 partition L and refine the four first-kernel routes.

For a written centered lift a in {-1,0,1}^2, the source C_a={x in L:z(x)=a mod3} has exact reading image a+3Z^2. Its COMPLETE scalar integer-valued polynomial bank of total degree at most h has the Newton basis

    binom((z_1-a_1)/3,i) binom((z_2-a_2)/3,j),
    i,j>=0,       i+j<=h.                                (7)

Mixed integer forward differences prove completeness on Z^2 after the displayed substitution. There are binom(h+2,2) columns, with numerical degree h and denominator/height cost polynomial in h and the written readings; they are acquired without source-word enumeration. This is the standard Newton arithmetic specialized to the ACTUAL acquired surjective reading image, not a conclusion about an arbitrary supplied pair of nonprimitive readings.

Already degree one gives a strict improvement on this selected function space. Fix the SAME rational coefficient metric H(c,b)=c^2+||b||_2^2 on f(z)=c+b dot z. On the whole source L the affine bank is Z{1,z_1,z_2}, with Schur dual content1. On C_a it is Z{1,(z_1-a_1)/3,(z_2-a_2)/3}. The constant projection of the new section is -a/3, its Schur form is I_2/9, and the dual Gram is 9I_2 with content9. Thus actual arithmetic, rather than scaling H, increases this quotient content by nine, while the physical direction of C_a has index9 in L and still has ambient content1 for N>=8.

For the explicit reference ||z||_2^2<=4, the full affine evaluation factor is kappa=5 and the centered radius is4. The whole-source content gate fails, whereas the conditioned selected-feature gate passes. For a=(1,1), its only reading label is z=(1,1); this label is recovered classically from the supplied diagonal integer embedding or by the ordinary list decoder. The integer fiber {x in L:z(x)=a} has rank N-2 and is acquired exactly by normal forms. Finding its least original word, or proving that this particular reference retains an original minimum, remains unpaid here. The nine-class selector alone retains all words; the added reading-radius reference has no such all-input guarantee. Tensoring (7) is not needed for this degree-one control and is not claimed to solve those remaining fibers.

## 6. Exact dependencies and remaining operation

The complete four-neighbor93 is [FOUR_TERNARY_NEIGHBOR_COVERS_AND_HOMOGENEOUS_CONTENT_GROWTH.md](FOUR_TERNARY_NEIGHBOR_COVERS_AND_HOMOGENEOUS_CONTENT_GROWTH.md), SHA256 `592b3a78deff5df26047ae61132e832f842792445f0fae4beca99d25e5f8720a`. Its full author readback, actual intersections, original-height resets and reversible routing are retained. This companion does not alter it.

The directly operative published acquisition theorem is [ADDITIVE_TRANSLATION_POLYNOMIAL_VALUE_ACQUISITION.md](ADDITIVE_TRANSLATION_POLYNOMIAL_VALUE_ACQUISITION.md), SHA256 `1a5e2c5077ecf398fe552067ff15f17c2377adc7e68ec3b6b49ecee2112d3811`, freshly read in FULL through(10), Sections1-5. Its actual affine-value generators, identity quotient and section, complete denominator transport, numerical-degree price and uncapped limitation are used exactly. This is a composition with its established translation/HNF operation, not a new general acquisition algorithm.

The ordinary content/closed-radius-one reader is the published [ORDINARY_INTEGRAL_DUAL_CONTENT_AND_LARGE_BANK_AFFINE_LABEL_DECODING.md](ORDINARY_INTEGRAL_DUAL_CONTENT_AND_LARGE_BANK_AFFINE_LABEL_DECODING.md), SHA256 `dc0845fd25c7ebb3be457b274140f752fb592ad6ee7f58be859d73448b157c8e`, freshly read in full; primary26.1 and its separately paid advice were refreshed. The output retains its complete-list probability and omission semantics. No larger radius or integer-coordinate embedding is inferred.

The positive acquired object is exact polynomial arithmetic on a disjoint, input-derived, original-minimum-retaining portfolio, with finite quotient and tensor closure priced. A uniform source-specific useful coefficient or an actual cap-module computation is not claimed. No dyadic grade-image counter or broader impossibility is imported into this companion.

Reviewed private precursor: SHA256 `1dae58b660b68b4bb30ca2d69c1ae21f9c4d4c64441dea126fb42f8a393a3ce9`. This repository copy changes only publication metadata and citations. Private-source hashes identify the reviewed snapshots; linked repository copies may include their recorded publication changes.
