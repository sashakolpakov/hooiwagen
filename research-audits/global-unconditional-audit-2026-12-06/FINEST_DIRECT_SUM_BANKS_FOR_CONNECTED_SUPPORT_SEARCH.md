# Acquiring the finest direct-sum banks for connected-support search

Alexander Kolpakov — Advent 2026

Analytical note, 11 December 2026. This applies an existing finite-group decomposition to the candidate support groups of [CONNECTED_SUPPORT_COMPONENTS_OF_AN_ORIGINAL_SHORTEST_WORD.md](../dyadic-single-row/CONNECTED_SUPPORT_COMPONENTS_OF_AN_ORIGINAL_SHORTEST_WORD.md) (the frozen source identified below). It removes a supplied or guessed bank partition. It does not guarantee small bank orders, a small support allowance, or an inexpensive original shortest-vector search. The analysis uses no mathematical program, experiment or test.

## 1. Written groups and the exact claim

Let H be a finite abelian group given by an integer presentation. Let E={1,...,m} index written subgroups H_i of H, each specified by actual generators, and put H_0=sum_(i in E) H_i. An admissible bank partition P of E satisfies

    H_0 = direct_sum_(B in P) H_B,    H_B=sum_(i in B) H_i.     (1)

Each original H_i must remain entirely in one bank. The partition is not an abstract decomposition into cyclic or primary factors: for example a single H_i=Z/6 remains a single bank.

There is a unique finest admissible partition P_*. It is acquired by deterministic integer normal forms and a graph in time polynomial in the entire written group data. It needs no factorization, quantum subroutine, real-logarithm oracle, or enumeration of subsets of E. Every admissible partition coarsens P_*. Each zero subgroup is a singleton of P_*; if E is empty, the output is empty. These statements include H_0=0.

The general decomposition mechanism is prior. [CENTERED_CLASS_COMPONENTS_FOR_A_PRESCRIBED_PROFILE.md](../dyadic-single-row/CENTERED_CLASS_COMPONENTS_FOR_A_PRESCRIBED_PROFILE.md), section "Computing all independent components," gives both canonical relation-lattice HNF and pinned submodular minimization for individual charges. Its explicit predecessor [AFFINE_SCORE_FACTORIZATION.md](../dyadic-single-row/AFFINE_SCORE_FACTORIZATION.md), section "Computing and using the finest split," gives the same HNF criterion for residue readings. The extension here is to keep all generators of each prescribed H_i together, and then apply the resulting optimum partition to the connected-support allowance.

## 2. Factorization-free acquisition

Remove the zero H_i temporarily, remembering them for singleton output. List generators h_1,...,h_d of all the remaining groups; retain the ownership label i of each generator. Integer normal forms acquire the full-rank relation lattice

    Lambda = {a in Z^d : sum_l a_l h_l=0 in H_0}.              (2)

For example, in a full-rank presentation H=Z^q/BZ^q with generator matrix C, project the integral solutions of C a=B b onto the a-coordinates and take a lattice basis. No element of H is enumerated. The quotient Z^d/Lambda is exactly H_0.

Take the unique square column Hermite normal form R of Lambda, in a fixed original coordinate order and fixed positive-pivot convention. In a graph on {1,...,d}, join i and j whenever i!=j and R_(i,j)!=0. Also add a spanning star joining all generators with the same ownership label. Take graph components. Every ownership label lies entirely in one component; the corresponding collections of labels are the nonzero banks. Reinsert each discarded zero group as its own singleton bank.

Here is the full zero-cut proof, including the grouping constraint. For a coordinate set J, write Z^J for its coordinate sublattice. The two generated subgroups on J and J^c have zero intersection exactly when

    Lambda=(Lambda intersect Z^J) direct_sum
                         (Lambda intersect Z^(J^c)).          (3)

Indeed a relation a_J+a_(J^c) shows that their two images are opposite elements of the intersection. If the intersection is zero, both parts are relations. Conversely any common group element has two coordinate lifts whose difference is a relation; (3) then makes each lift a relation, so the element is zero.

If (3) holds, interleave the two zero-padded column HNFs in their original pivot order. The result satisfies the defining triangular and reduced-entry conditions of the global column HNF. Uniqueness makes it R, so every entry across the cut is zero. Conversely, if no HNF graph edge crosses the cut, every column is supported on its side and (3) follows. Thus the HNF graph components are exactly the finest independent pieces of the individual generator list.

An admissible partition of the original groups must also keep all generators of each H_i together. It therefore cannot cut either kind of graph edge. Conversely, joining previously independent generator components only merges their direct factors, so the augmented graph still gives a direct sum. Its component partition consequently refines every admissible bank partition, proving both existence and uniqueness of P_*.

The final groups and orders are acquired by HNF/Smith arithmetic. As an independent exact check, verify

                   product_(B in P_*) |H_B| = |H_0|.         (4)

Together with the original generators this verifies the direct-sum condition. Fineness is witnessed by the canonical HNF and mandatory ownership edges, not merely by this product check.

## 3. Equivalent integer submodular formulation

The proposed submodular route is also correct, although the preceding route avoids its extra factorization. Factor |H_0| once and define, for J subset E,

    f(J)=sum_(p divides |H_0|) v_p(|H_J|),
    g(J)=f(J)+f(E\J)-f(E).                                   (5)

Use f=g=0 when H_0=0. These are integer values in [0,log_2|H_0|], not logarithms returned approximately. The subgroup product formula gives

    f(J)+f(T)=f(J union T)+sum_p v_p(|H_J intersect H_T|)
                  >= f(J union T)+f(J intersect T).          (6)

Hence f is submodular, and so is g, which is also symmetric. Because H_J+H_(E\J)=H_0, (5) is exactly the sum of the prime valuations of |H_J intersect H_(E\J)|. Thus g>=0 and g(J)=0 exactly for a direct split.

For each distinct i,j minimize g(X union {i}) over X subset E\{i,j}. This is an ordinary submodular function on m-2 elements. The minimum is zero exactly when a zero cut separates i and j. All group sums and orders in its oracle are obtained by HNF; valuations are computed from the one verified factorization. No subgroup elements or set partitions are enumerated.

The zero cuts form a Boolean algebra: if g(J)=g(T)=0, submodularity and nonnegativity give zero on their union and intersection; symmetry gives complements. Its atoms are exactly the equivalence classes of labels no zero cut separates. Each atom is itself a zero cut, so its subgroup meets the sum of all other atoms trivially. The atom groups therefore have internal direct sum. Every admissible bank is a zero cut and hence a union of atoms. This proves the same unique partition as Section 2, without an unproved inference that pairwise tests automatically coexist.

Equivalently the projection associated with a zero split acts as zero or identity on each H_i. Two such projections commute on every generator and therefore on H_0. This gives the same simultaneous refinement; the Boolean-algebra proof already suffices.

Schrijver's primary value-oracle theorem supplies polynomially many rational arithmetic operations and oracle calls for each pinned minimization. Its Section 5 bounds the iterations polynomially in the ground-set size; Section 2 allows exact rational oracle values. Here the small integer value range and rational determinant bounds give polynomial bit arithmetic. There are at most m(m-1)/2 pinned problems. [Schrijver, JCT B 80 (2000), 346--355, DOI10.1006/jctb.2000.1989](https://ir.cwi.nl/pub/2108/2108D.pdf).

If this optional route is used, bounded-error quantum integer factorization can be amplified to failure allowance delta. Verify every prime factor and the full product before use; all recursive factors, failed attempts and amplification are paid by a polynomial in log|H_0| and log(1/delta). All later oracle answers and minimizations are exact. In contrast, Section 2 is wholly deterministic and has no such failure event.

## 4. Optimality for the connected-support allowance

Apply the result after the connected candidate supports of the original sparse surrogate graph have been enumerated and their actual through-U groups H_i have been acquired. These may be A_S(U), or the particular written overgroups used by that theorem; optimize only within that fixed choice. The proof does not replace them by ideal closures or split one unknown component among several banks.

For a nonempty candidate list define

    M_* = max_(B in P_*) |H_B|,
    c_* = floor(kappa [1+floor(log_2 M_*)]).                  (7)

Every admissible partition P coarsens P_*, and every one of its bank orders is the product of the orders of the fine banks it merges. All factors are positive integers. Consequently

            max_(B in P) |H_B| >= M_*.                       (8)

Thus P_* minimizes the maximum bank order and the coarse component allowance supplied by (7). Zero banks have order one and contribute the correct allowance one before the kappa factor. If there are no candidate supports, handle the empty search directly instead of taking an undefined maximum. The support bound, incumbent, surrogate comparison and the original section solves remain the hypotheses and operations of the connected-support theorem.

At kappa=1, the optional grade-filtered allowance also cannot worsen under this refinement. For every fixed grade t, a fine bank's through-t subgroup lies in the corresponding coarse bank's through-t subgroup. Hence its first grade b_(B,i) at which the order reaches2^i is no earlier (infinity allowed). The necessary sum of prefix grades in that theorem is therefore at least as strong in a fine bank. Taking the maximum possible component count over fine banks is no greater than for any coarsening. This conclusion concerns the stated filtered test, not all possible arithmetic information on firsts.

## 5. Full written cost and what has been removed

Let W be the total bit length of the ambient group presentation and all retained subgroup generators, including the ownership labels. The HNF algorithm, all graph edges, all output bank groups and verification(4) cost W^{O(1)} deterministic bit operations, with an absolute exponent. Intermediate matrices may be reduced after each subgroup enlargement. Since [Z^d:Lambda]=|H_0|<=|H|, the canonical full-rank HNF entries have bit length O(1+log|H|); the transformations and source lifts have polynomial written height. Numerical group orders are never enumeration costs here.

In the connected-support application, the groups are acquired once per connected set, including every false candidate set, not once per tuple of components. If their stored count and acquisition clock are bounded by

    2^{O(log(2N)+s log(2+Delta)+fs)} poly(beta),               (9)

then this additional polynomial processing is absorbed into that same form with changed absolute constants and a fixed exponent on original beta. The subsequent original search retains the predecessor's bound

    2^{O((1+c_*)log(2N)+s log(2+Delta)+fs)} poly(beta),        (10)

alongside its separately priced chart, surrogate, support allowance and incumbent acquisition. Every original first and all ties are retained exactly as there: the partition only improves the proved component allowance; original membership and original energy are unchanged. Any errors in upstream bounded-error acquisition remain separately amplified and charged. This deterministic preprocessing introduces none.

The operation replaces the supplied/guessed partition by an attained optimum for the written subgroup bank. It does not guarantee that M_* or c_* is small. One nonzero H_i may already force a large bank, or relations may connect every candidate group. It does not prove a useful sparse surrogate, small support, inexpensive restricted SVP, or a universal practical shortest-word algorithm. No implementation or performance evidence is asserted.

## 6. Frozen antecedents and attribution

- [CONNECTED_SUPPORT_COMPONENTS_OF_AN_ORIGINAL_SHORTEST_WORD.md](../dyadic-single-row/CONNECTED_SUPPORT_COMPONENTS_OF_AN_ORIGINAL_SHORTEST_WORD.md) is the peer source with reviewed SHA256 758cb55782e7179385925f3b6b0da13774b90385c66db95f77733f735ea5a2e4. Its signed-component collision argument, actual candidate groups, grade filtration and original section reader are the operative application.
- [CENTERED_CLASS_COMPONENTS_FOR_A_PRESCRIBED_PROFILE.md](../dyadic-single-row/CENTERED_CLASS_COMPONENTS_FOR_A_PRESCRIBED_PROFILE.md), SHA25640b2d1f0d030b8af4be56ccac07c73fc4b3e932cd04fd188e0b42814e19d984a, section "Computing all independent components," already gives both HNF and pinned submodular procedures for class charges. It was fully read before this note.
- [AFFINE_SCORE_FACTORIZATION.md](../dyadic-single-row/AFFINE_SCORE_FACTORIZATION.md), SHA256c62b83593d43657658dea317ab4b55cd44c2040153ca9847a3266b374c204310, section "Computing and using the finest split," is the earlier HNF direct-sum criterion for residue readings. It was also fully read.

The predecessor search and factorization-free route were independently identified by the Pieri auditor during this task. Root proposed the subgroup-bank submodular formulation and its allowance consequence. The contribution of this note is the precise grouped-generator application and its complete cost/scope ledger, not a new general finite-group decomposition or submodular minimization theorem. The original reviewed source hashes are retained for attribution; this publication copy changes only presentation and source links.

Publication provenance: the reviewed original text has SHA256 919ad2f838a7d9ba462c8c8dbcc30e624938dcbbc346ebb8ebb23ad6ca28c073. This copy changes only the private-status wording and source-reference presentation; the mathematical statements, proofs and cost bounds are unchanged.
