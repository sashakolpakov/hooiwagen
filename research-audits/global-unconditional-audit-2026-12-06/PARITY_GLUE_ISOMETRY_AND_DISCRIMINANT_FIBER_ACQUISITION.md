# Parity-glue isometry and discriminant-fiber acquisition

Constructive note, 10 December 2026. Root requested an acquired decoder for the actual common class-state labels. The proof auditor proposed the parity-glue isometry decoder; the Socratic peer independently checked its graph atoms, sign recovery and short-primal cost. The results auditor proposed the discriminant-c-squared enumeration that removes the known-address premise. This note supplies both algorithms, their false-input checks and their coherent finite-fiber interface. It does not acquire an unknown winning reflection or a minimum-bearing address. No mathematical programs, tests, builds or publication changes are used.

## 1. Ordinary decomposition from a supplied short primal frame

We first isolate the exact input needed below. Let M be a positive integral lattice of rank D, with a written Gram and D independent ACTUAL primal vectors chi_i of norm at most P. They need not form a basis. Membership, independence and the norm bounds are checked. Replace P by an integer upper bound at least two. There is a bounded quantum algorithm acquiring the complete ordinary orthogonal atom decomposition of M with failure at most epsilon, at cost

    (DP)^(O(log(2D))) poly(beta, log(2/epsilon)),             (1)

where beta includes the Gram and supplied vectors and its exponent is absolute. Every returned decomposition is an actual orthogonal decomposition; an incomplete output is a coarsening of the true atom decomposition.

Here is the direct preparation argument, so no dual-advice or isometry oracle is hidden in (1). The Gaussian basis-flag construction applied to the chi_i gives a basis with Gram-Schmidt lengths at most P. Sample the positive-amplitude Gaussian ON M at s^2=dP^2 using the proved general lattice Gaussian circuit. Use nu=4Dd samples and the cutoff s_*^2=dP^2(D+2d)/3. The Gaussian subspace and tail bounds depend on this short primal frame and the dual mass of M, and do not require M# to be integral. They give the same rank/cutoff error bound as the class-state proof.

For a full-row-rank tuple Y, acquire Y=B_Y T_Y by canonical row HNF, with B_Y a basis of the entire M. The label is (B_Y mod 2^kappa M, Gram(B_Y),T_Y). Integrality of M makes every reading b(y_j,chi_i) an integer. Centered recovery from the first label and T_Y, with 2^kappa>=2dP^2, has exactly the proved pairing-tail bound. Reversible subtraction therefore prepares the normalized ideal class state, including work, to error at most sqrt(3(nu+D+Dnu)exp(-d))+epsilon_G. No postselection or unknown Gaussian normalizer is used.

The group Gamma_I of matrices modulo 2^(kappa-1), with law X*Y=X+Y+2XY, acts on the first label by I+2X. Its stabilizer is principal-two O(M). Level-four Minkowski injectivity makes this an elementary abelian group of at most D generators, disjoint from the first deeper central layer. The corresponding projectors are ALL integral orthogonal endomorphisms of M; their Boolean algebra has top I and its atoms are the ordinary indecomposable summands.

Thus the already proved central-character tensor conversion and generator recovery apply. A genuine output represents -p in M coordinates. Lift p chi_i using the integer readings b(p chi_i,chi_j), bounded by P^2. Solve with the independent frame and certify p^2=p, self-adjointness, and integrality of p in the actual M basis. Every accepted output is sound. Boolean refinement from I produces the claimed safe coarsening. The same simultaneous parameter loop as in the ordinary low-modulus companion, with c=1 and R=P^2, gives d=O(log^2(2DP)), kappa=O(log(2DP)) and the cost (1). Repeating and keeping the longest valid atom list amplifies completeness. This proof samples M directly; it does not invoke short-vector acquisition on an unknown isometric lattice or feed a nonintegral Gram into an integral-lattice theorem.

## 2. Isometry with a supplied residue modulo four

Let L_1,L_2 be positive integral lattices of the same rank N, written in actual bases with Grams G_1,G_2. Supply independent primal frames of norm at most P in both lattices, and a matrix F modulo four. The following bounded algorithm returns the UNIQUE integral isometry

    U^t G_1 U=G_2,    U in GL_N(Z),    U=F modulo four,     (2)

if it exists, with the completeness probability and cost from (1) in dimension 2N. Every nonempty output is verified exactly. No existence promise is required. Immediately reject if F is not invertible modulo two or F^tG_1F differs from G_2 modulo four.

Form the ACTUAL parity-glue lattice

    M_F={(u,v) in L_1 direct-sum L_2 : u=Fv modulo 2L_1},  (3)

with the sum metric. HNF acquires its basis. It is integral and contains 2(L_1 direct-sum L_2). The doubled supplied frames in the two factors are 2N independent primal vectors in M_F of norm at most 2P. Thus Section1 prices its complete ordinary decomposition with a fixed original-height exponent.

Suppose an isometry U satisfying U=F modulo two exists. The involution S(u,v)=(Uv,U^-1u) preserves M_F. Write u-Uv=2a. Then

    (I-S)(u,v)/2=(a,-U^-1a)

belongs to M_F because a and U(-U^-1a)=-a agree modulo two. Hence its graph-minus and graph-plus projections are integral ordinary projections. More precisely,

    M_F = {(a,U^-1a):a in L_1}
          orthogonal-sum {(a,-U^-1a):a in L_1}.             (4)

Each graph has twice the L_1 metric. Uniqueness of ordinary orthogonal atoms implies that EVERY atom of M_F lies in one graph and projects injectively to an actual indecomposable orthogonal atom of L_1 and of L_2. Its two coordinate norms agree. Each L_1 atom occurs exactly twice among these projections, once from each graph.

This gives an explicit reconstruction from the complete atom list. Compute both coordinate images of every atom by normal forms. Group equal actual first-factor image lattices; choose one graph atom per group by a deterministic ordering. Its coordinate relation gives an isometry from its second image to its first image. Assemble these maps to obtain U'. The first images form an orthogonal direct sum L_1 and the second images form one of L_2, so U' is integral unimodular and isometric. Equation(3) gives U'=F modulo two. All these assertions are checked exactly; if a failed/incomplete decomposition does not supply such a reconstruction, reject it.

Let p_i be the integral orthogonal projections onto the resulting first-factor atoms. Any isometry U as in (2) differs from U' by an element of principal-two O(L_1), hence by independent signs on these atoms. For each i choose epsilon_i in {1,-1} satisfying

    epsilon_i p_i U' = p_i F modulo four.                  (5)

At most one sign works: p_i U' has a nonzero entry modulo two because the image atom is a nonzero direct summand. If no sign works, reject. Otherwise assemble U=sum_i epsilon_i p_i U' and verify all of (2). On the complete decomposition event this succeeds exactly when (2) has a solution. Its uniqueness follows from the modulus-four lemma applied to the quotient of two solutions. Incomplete outputs can only give an exactly verified solution or a false negative; no incorrect isometry is accepted.

The graph construction proves this is a genuine decoder with supplied mod-four information, not a general lattice-isomorphism oracle. Without that residue the sign/graph construction does not supply the missing parity matching.

## 3. The input to the address-free fiber algorithm

Now let L=Z^N have a positive integral unimodular Gram G, and let c>=3 be ODD. Consider the common physical class states of the index-c family

    K_A={y in L:b(y,a)=0 modulo c},

where A is a primitive cyclic line of order c in L/cL with q(a)=0 modulo c. Their original Gram determinant is c^2. Fix the common Gaussian width and cutoff as in the common-action source. Express the cutoff as an original squared-norm bound rho^2, and write all Gram labels below in the ORIGINAL b metric. A label in b/c is converted by multiplication by c.

The supplied coarse label consists of a residue matrix B_0 modulo 2^j with j>=2, an original Gram Q, and a canonical full-row-rank row-HNF matrix T. Its fiber is the set of ALL physical integer matrices B such that

    B^t G B=Q,  B=B_0 modulo 2^j,
    BL=K_A for one valid address A,
    Y=BT has each original squared norm at most rho^2.     (6)

Here the abstract column lattice of Q is Z^N; BL denotes its image in the original L, not a presupposed known address. Each B determines that address, the tuple Y, and the original full class label. Immediately reject malformed T, nonintegral or nonpositive Q, det Q not equal to c^2, singular B_0 modulo two, or any failure of the cutoff tests on the diagonal of T^tQT. Exact positivity, determinant, rank and HNF tests have polynomial bit cost. No shortest-word input occurs in (6).

## 4. Enumerating the discriminant extensions and all embeddings

Let K_0 denote the abstract integral lattice with Gram Q. Its discriminant group K_0#/K_0 has exactly c^2 elements. Smith normal form lists and computes in this finite group with polynomial cost in N, numerical c and the written bit height. Every subgroup has a generating tuple of length at most floor(log_2(c^2)): adjoining a needed generator at least doubles its order. Enumerate all such tuples, compute their subgroups, and deduplicate canonically. The total count is bounded by

    (c^2+1)^(1+floor(log_2(c^2))) = c^(O(log(2c))).         (7)

For every subgroup H of order c, acquire its preimage E in K_0#. Test that the Gram of E is integral. Its determinant is then det(Q)/[E:K_0]^2=1, so E is a written positive integral unimodular lattice. This enumerates EVERY integral unimodular overlattice of K_0 of index c, and possibly additional candidates later removed by address tests. There is no large-prime factorization assumption or enumeration of c^(N-1) possible physical addresses.

Write T_E for an acquired basis of E in K_0 coordinates. Because [E:K_0]=c, cT_E is integral, T_E^-1 is integral, and denominators of T_E divide the odd integer c. The supplied physical residue extends UNIQUELY to

    F_E=B_0 T_E modulo four.                               (8)

This follows also because K_0/4K_0 -> E/4E is an isomorphism at odd index. Test the necessary invertibility and metric congruence in Section2. Acquire independent short primal vectors in E by the proved short-dual algorithm: E is unimodular, so its dual vectors are actual primal vectors, with norm bound 12N. Verify them. The same acquisition for L is shared across all candidates. The advice output is not an unknown isometry or shortest word.

Apply Section2 to E and L with residue (8). If an isometry U_E is returned, put

    B=U_E T_E^-1.

Check all of (6), including the FULL supplied residue modulo 2^j. In addition require L/BL to be cyclic of order c; acquire its primitive annihilator line under G modulo c and verify q(a)=0 modulo c. For composite c these cyclicity and isotropy filters are explicit, not inferred from the order of H. Recover A and Y, sort the verified matrices B and remove duplicates.

Every true fiber member is found on the completeness event. Indeed its inverse image of L is an integral unimodular index-c overlattice E of K_0, hence appears in the enumeration. The embedding E->L satisfies (8), and Section2 recovers its unique mod-four isometry. Conversely every accepted matrix passes all actual address, tuple and isometry checks. There is at most ONE accepted B for each E: two such embeddings differ by an isometry congruent to identity modulo four. In particular the fiber size is bounded by (7), independently of the number of all possible addresses.

The list is a list of FULL physical B matrices, not merely isometry classes or unlabeled addresses. At the stated j>=2, there is also at most one such B for any fixed physical K: two would give an isometry of K congruent to identity modulo four on K, because [L:K]=c is odd and 4L intersect K=4K. Minkowski forces them equal. Thus deduplication by B and by its recovered address agree on this fiber. In particular a nontrivial element of Aut(L)[2] cannot silently duplicate a listed B while preserving its mod-four residue. No analogous uniqueness or uniform quotient is asserted for a merely mod-two coarse label.

All normal forms, Gram transports and subgroup data have bit height polynomial in N, log c and the original/coarse-label height beta. Quantum acquisition and isometry calls are made for every retained extension, with their false calls charged. Amplify each to a failure budget epsilon divided by the explicit upper bound (7) and the bounded number of subcalls. The full sorted list is then correct with probability at least 1-epsilon, at total cost

    exp(O(log^2(2N)+log^2(2c)))
          poly(beta, log(2/epsilon)).                      (9)

The exponent on beta is fixed. The large Gaussian cutoff need only have polynomial binary height here: the per-extension isometry calls use new short primal frames on UNIMODULAR E and L, not the possibly long columns of a hidden B. In the fixed-known-address version, Section2 instead uses the acquired short frame of K_A and independent columns of T in K_0; their cutoff norm is numerical data and is charged in (1).

## 5. Clean coherent lists, uniform fibers and equal normalizers

Fix a written bound on input-label heights and sizes. All loops and registers above have bounded lengths determined by those parameters and (7). On every quantum branch the output list contains only exactly verified members of (6); on the joint completeness event it is the same deterministic sorted full fiber. If the fiber is empty, the correct list is empty. This supplies a bounded-error computation of an ordinary finite classical function, not a random choice of an embedding.

Its clean coherent version uses compute, copy the canonical list, and inverse compute. If the failure probability on each input is at most epsilon, the vector error is at most 2sqrt(epsilon). This follows by comparing the copied output with the fixed correct list: the good subspace is identical, and the bad subspace has norm at most sqrt(epsilon). The input-label register remains present, so the same bound holds uniformly on entangled superpositions of labels; it is not multiplied by the number of possible labels. Invalid inputs use a fixed empty-list convention.

From a nonempty acquired sorted list of f members, f bounded by (7), prepare a uniform index and reversibly look up its member. Bounded-register controlled rotations give any requested vector accuracy with cost polynomial in the numerical list size, label height and log inverse accuracy. Uncompute the index by the distinct-member lookup and clear the list by inverse clean computation. The result is an approximate normalized uniform state on the exact fiber, with the additional computation/uncomputation errors charged. For f=0 retain an explicit empty flag. No postselection or unknown counting oracle is used: the relevant count f is the acquired list length. Known computable phases or weights on the list may similarly be included with their numerical approximation price.

There is also an exact Gaussian fact useful to a subsequent state conversion. Every two members B,B' of a nonempty fiber give a b-isometry B'B^-1:K_A->K_(A'). Therefore their complete cutoff tuple sets are in weight-preserving bijection, and their Gaussian class-state normalizers are equal. For the particular tuples BT and B'T the individual weights are also equal, since their tuple Grams are both T^tQT. Thus a common UNIFORM address superposition gives equal positive conditional amplitudes on this fiber. An arbitrary nonuniform input address superposition retains its actual coefficients; this lemma does not replace them by uniform amplitudes.

The acquired B matrices also determine their exact old first labels and every finite central-translation residue used in a supplied orbit test, so character phases can be computed and checked on this finite list. Establishing that a proposed tensor conversion has the desired representation, cancellation and normalization remains a separate proof. The present theorem neither creates a common hidden subgroup over all addresses nor identifies an unknown winning reflection.

## 6. Operative sources and retained boundary

The ordinary principal-two and parameter arguments extend [ordinary summands of low modulus sublattices and reflection incidence](ORDINARY_SUMMANDS_OF_LOW_MODULUS_SUBLATTICES_AND_REFLECTION_INCIDENCE.md), historical private review SHA256 c1821904779e36f51c3a79493001513112bed7da3811645cd8a635c0b5901e74, independently FULL-reviewed. The common physical labels and exact cross-isometry kernel are those of [commensurable short lines and common action class states](COMMENSURABLE_SHORT_LINES_AND_COMMON_ACTION_CLASS_STATES.md), historical private review SHA256 e18c6a4edd25e3c4596c9d59b3a08ff78c31e3fec471de88e5d32209c4019bc3. Frozen predecessors are unchanged.

The entire operative Gaussian/class-state and subgroup-conversion bodies were freshly read for these compositions: published [GAUSSIAN_CLASS_STATE.md](../../manuscript/advent-2026-working/GAUSSIAN_CLASS_STATE.md) SHA256 f8b536304273aac77aa72a2893e0b81249a316bbd402d4eafc29c208b9d53d31 and [SUBGROUP_RECOVERY.md](../../manuscript/advent-2026-working/SUBGROUP_RECOVERY.md) SHA256 347d96b0acdf1e0592159ed1a018ff1ca8cb6fa93ea0608db0384135cd33e1a5 at base28f38ca. The complete prior classical/bootstrap reviews are retained; the operative published [DUAL_GAUSSIAN_BOOTSTRAP.md](../../manuscript/advent-2026-working/DUAL_GAUSSIAN_BOOTSTRAP.md) hash is 46fa7ba3482be671128827f32d7525e044eba3ea6324162502c52e866badb63a. Standard exact normal forms and finite-gate compilation retain their explicit inherited scope. This is a new paid acquisition theorem for a finite fiber, not a claim of unrestricted SVP coverage.
