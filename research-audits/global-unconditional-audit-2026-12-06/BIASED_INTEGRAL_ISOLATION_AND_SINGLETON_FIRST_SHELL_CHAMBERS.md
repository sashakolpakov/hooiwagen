# Biased integral isolation and singleton first-shell chambers

Alexander Kolpakov — Advent 2026

Analytical proof note, 11 December 2026. Revision 2; the original proof remains frozen separately.

This combines actual short dual readings with an inverse-frame perturbation. A polynomial bank of source-built chambers contains a chamber whose intersection with the original first shell is exactly one word after root normalization, with declared confidence. The bank does not identify that chamber, compute its word, or acquire its finite value lattice. In particular this is a formation theorem, not a shortest-word algorithm.

The bounded-normal isolation principle itself is not new here. The useful conjunction is a uniform arbitrary-bias isolation gap, a paid actual dual reading bank, a controlled nonlinear inverse frame, and an earliest adjacent chamber which realizes the isolated word. All arithmetic is on the original supplied source.

## 1. Actual input and short integral readings

Let n>=2 be dyadic, K=Q(zeta_(2n)), R=Z[zeta], and let I be a fractional unary R-ideal with its original positive rational invariant metric. Keep its original objective and every exact transport. Suppose a certified nonzero frame F0 in I has been acquired, with

    V0=F0^(-1) I containing R,
    Q0=[I:F0R]^(1/n),
    q0(x/F0)<=1/4 for every original first x.             (1)

Here q0 is the ordinary coefficient norm. Chapter 42 supplies such F0 with Q0 polynomial in n at fixed declared parameters. Choose an integer P0 with Q0<=P0<=2Q0.

The coefficient dual V0* is an actual R-ideal contained in R. It has squared normalized determinant Q0^2. The unary canonical filtration has a single native scale, so Chapter 35's independent-short-word construction supplies a nonzero

    v in V0*,             ||v||_0<=2000nQ0.               (2)

Use its bounded clock and declared failure budget. Membership, nonzeroness and the looser written bound ||v||_0<=H, where

    H=2000nP0,

are verified exactly. On an exhausted recognized-failure clock no subsequent output is asserted. This is a native-rank-one short-word acquisition, not a short ordinary lattice-basis assumption.

For 0<=i<n, define the actual integer readings

    ell_i(z)=<z,zeta^i v>_0
            =coeff_0(z bar(v) zeta^(-i)),       z in V0.   (3)

They are integral by the dual ideal condition. The n rotations of a nonzero v span K over Q, so the reading vector is injective. For the finite set

    S={x/F0 : x is an original shortest nonzero word},

(1)--(2) imply

    ell_i(z) in Z,        |ell_i(z)|<=B:=ceil(H/2).        (4)

The set S and its words are not computed. They occur only in the proof. S is finite, nonempty, and invariant under every signed cyclotomic root.

## 2. A finite isolation lemma with arbitrary biases

Let S be any finite set equipped with an injective vector of integer readings ell_i:S -> {-B,...,B}, for 0<=i<n. Give each z in S an arbitrary fixed real bias b(z). Fix Delta>0. Choose independent uniform integers a_i in {-R0,...,R0}, and define

    L_a(z)=b(z)-sum_i a_i ell_i(z).                       (5)

The probability that the largest value in (5) is not uniquely separated from every other value by at least Delta is at most

    2nB (floor(2Delta)+1)/(2R0+1).                       (6)

To prove this, condition on all weights except a_i. For each attained integer reading t, let b_t be the maximum of b(z)-sum_(j!=i) a_j ell_j(z) over ell_i(z)=t. There are at most 2B+1 such numbers, regardless of the cardinality of S. The best value in that group is b_t-a_i t.

The upper envelope F(t)=max_s(b_s-s t), taken on the whole real line, has at most 2B genuine breakpoints. Suppose at an integer t a winning group and a different group are separated by less than Delta. If t is a breakpoint there is nothing to prove. Otherwise F is one affine function on the open face containing t. Move toward the intersection of this active line with the competing line. Its distance is less than Delta because the two slopes are distinct integers. Before or at that intersection a genuine envelope breakpoint must occur: otherwise the competing line would overtake the active line inside the same face, a contradiction. This reasoning also covers competing lines which are never themselves maximal.

Thus a near-tie of different groups puts t within Delta of a genuine breakpoint. Each such neighborhood contains at most floor(2Delta)+1 integers. Breakpoints outside the sampling interval are retained if their neighborhood meets it; the same total count applies. If distinct global maximizing or near-maximizing words lie in the same group for coordinate i, choose a coordinate where their injective reading vectors differ. Union over i proves (6), including exact ties. Neither the envelope nor its breakpoints is computed by the algorithm.

For the remaining construction set

    Delta=32,
    R0=2^16 nB.                                         (7)

The failure probability in (6) is less than 1/512. Sample each weight exactly uniformly from this symmetric integer interval by rejection from a b-bit register, b=ceil(log2(2R0+1)). Use at most ceil(log2(512n)) attempts per coordinate; if no draw is in {0,...,2R0}, return recognized failure. The per-attempt acceptance exceeds one half, so the total clock-failure probability is at most 1/512. Conditional on all these bounded samplers succeeding, the weights remain independent and exactly uniform on the stated symmetric interval. All subsequent probability estimates refer to this exact conditional law; the clock failure is added separately.

## 3. Encode the isolation in an actual frame

Put d_i=bar(v)zeta^(-i). These lie in R because v lies in R. For the sampled weights form

    g=sum_i a_i d_i in R.                               (9)

The signed rotational coefficient matrix has squared row norms ||v||_0^2. Since the weights are independent and centered with variance at most R0^2,

    E g_j^2 <= R0^2 ||v||_0^2 <= R0^2 H^2,
    E ||g||_1 <= nR0H.

Set, before drawing any weights,

    L0=256nR0H.                                        (10)

After forming g, test ||g||_1<=L0 exactly. Reject if it fails. Markov's inequality gives rejection probability at most 1/256 under the exact weight law. No independence between this rejection test and the isolation event is assumed.

Choose M to be the least power of two satisfying

    M>=16L0^2,

and define the new actual frame

    F=F0(M+g),        V=F^(-1)I.                        (11)

On every accepted branch all its embeddings are nonzero because M>=2L0. Rejected branches are recognized failures, not useful-event postselection. Multiplication bounds give

    (M-L0)Q0 <= Q:=[I:FR]^(1/n) <=(M+L0)Q0,
    q0(x/F)<=q0(x/F0)/(M-L0)^2.                         (12)

Thus all original firsts are retained, with their unchanged original objective z -> q_I(Fz). The new scale is polynomial in n when Q0 is, although it is larger than Chapter 42's optimized scale. The exact integer index and pulled-back Gram are computed by field arithmetic and integer normal forms. No quotient coset enumeration is used.

Apply Section 2, on the exact unconditioned symmetric weight law before the norm test, with the fixed bias

    b(z)=M coeff_0(z),              z in S.              (13)

M is chosen from H,B,R0 before the random weights and is independent of their realized values. The identity in (3) shows that (5) is exactly

    L_a(z)=coeff_0(Mz-zg).

The exact inverse identity gives

    M^2 coeff_0(z/(M+g))=L_a(z)+e(z),
    e(z)=coeff_0(z g^2/(M+g)).                          (14)

Uniformly over every z in S, equations (1) and (10) imply

    |e(z)|<=sqrt(q0(z)) L0^2/(M-L0)
           <=L0^2/M<=1/16.                             (15)

This is a uniform bound on the entire unknown first shell. It uses neither its enumeration nor a minimum embedding of one of its words.

On the joint event of isolation and acceptance of the norm test, (14)--(15) therefore have the same unique maximizing word z_star. The gap in the exact constant coefficients is greater than

    31/M^2.                                            (16)

No change in tie ordering after observing the perturbation is hidden in this statement: the probability proof applies to the fixed original first shell, and the constructed exact maximum is its stated random isolated image.

## 4. Root invariance turns the maximum into a singleton chamber

Write S_F={x/F : x is an original first}, and let u_star=z_star/(M+g). Since S_F is root invariant, the largest constant coefficient among S_F equals the largest absolute coefficient at any position among its words. Let this common positive maximum be t. It is positive because the root orbit of a nonzero word has a positive constant coefficient somewhere.

Every other positive coefficient which could compete with this maximum is the constant coefficient of another root-rotated word in S_F. By (16), it is smaller by more than 31/M^2, unless that rotated word is u_star itself. Also (1), (12) give

    t<=1/M,        31/M^2>8t^2.                         (17)

Thus, apart from rotations of u_star, no other original first can reach any coefficient boundary within one full step of u_star's first boundary. The constant coefficient of u_star is positive. Choose the half-integer c immediately preceding 1/(2t), taking c=1/(2t)-1 when 1/(2t) is itself a half-integer. Then

    cu_star is coefficientwise centered,
    (c+1)u_star-[(c+1)u_star]_R=1.                      (18)

There are no other simultaneous wraps. If another original first satisfies the same normalized first-crossing conditions with carry 1 at this c, its positive constant coefficient must reach that first boundary too, contradicting the gap. Consequently the normalized chamber

    C_(F,c)={u in V : cu in [-1/2,1/2)^n,
                 (c+1)u-[(c+1)u]_R=1}                 (19)

contains exactly u_star from S_F. Before fixing the carry to 1, every original first crossing at this c belongs to that one signed-root orbit. At an exact half-integer boundary, negative rotations may cross one step later, so no claim that every orbit member crosses at the same c is needed. The half-open convention does not introduce another normalized word.

Since the closed original ball at its true minimum consists only of zero and first words, and zero does not satisfy (19), the same chamber intersects that actual minimum ball in exactly one word. This is a statement about the true finite cap. The algorithm does not know that minimum, and does not acquire or evaluate the chamber's finite point set.

## 5. A polynomial bank, with no occupied-label selection

Set

    Qmax=(M+L0)P0,
    Jmax=ceil(nQmax/2)+2.

Every nonzero u in V has q0(u)>=Q^-2 by ideal containment and AM--GM, so its largest absolute coefficient is at least 1/(sqrt(n)Q). Therefore the c in (18) lies among the source-computable half-integers j-1/2, 1<=j<=Jmax.

On an accepted frame, output all pairs (F,c) in this bank. The union of bounded weight-clock failure, isolation failure, and norm rejection has probability at most

    1/512+1/512+1/256=1/128.

Thus with probability at least 127/128 the trial returns a bank member with the singleton property (19). No occupied label, minimum word, reading vector, maximum, or root carry is supplied to or recognized by the algorithm. There is no conditioning on one of these unobserved objects.

Independent repetitions O(log(1/delta)) suffice to make failure at most delta. Acquire F0 and v with separately budgeted bounded recognized-failure clocks; all successful acquisitions are verified. Conditional on those written outputs, the isolation estimate is uniform. The final original objective is always evaluated in the original metric, never in a replacement coefficient objective.

## 6. Costs and the remaining missing operation

P0 is polynomial in n for the Chapter 42 source. H, B, R0, L0, M, Qmax and Jmax are then all polynomial numerical quantities with fixed exponents. Before the norm check, the deterministic bound ||g||_1<=n^2R0H still bounds every failed branch's encoding. All frame entries, inverses, HNF outputs and metric coefficients have polynomial original binary height. The isolation weights use fixed-size exact registers and the bounded clock stated above; no Gaussian evaluation is needed in this additional perturbation.

The dual short-word acquisition has native rank one and is paid by Chapter 35. All additional work is classical polynomial in n, the supplied original encoding, and log(1/delta). With the Chapter 42 starting construction, the total cost is strict quasipolynomial in n with a fixed polynomial original-height exponent. Every bank entry is charged. No loop over the numerical quotient order, the number of firsts, or their possible values appears.

The new output promise concerns singleton finite first-shell occupancy. Computing the actual finite value lattice on that singleton chamber would reveal a rank-one source-dependent object, but this construction does not compute it. It also does not establish a cap-protecting integral tensor metric, a passing affine 2g gate, or a recognized success flag for original recovery. Those remain distinct forward operations.

The result is consequently compatible with the adjacent diagonal neutral-line theorem: even a chamber containing one original minimum can have a full unbounded affine source. Singleton physical occupancy does not by itself shrink that unbounded coefficient lattice.

## 7. Attribution and static verification

Bounded integer normal isolation of a finite first shell is already used in the peer's first-shell theta and orbit reductions. Section 2 records the precise arbitrary-bias, quantitative-gap variant needed here. Its proof is included, so no first-shell evaluator is imported. The new step is its realization through an actually acquired short dual reading and a compact inverse-frame perturbation, with a uniform remainder and a concrete earliest chamber.

The Zariski reviewer independently proposed the same short-annihilator isolation construction during development. The parent checked the arbitrary-bias interface and then proposed the upper-envelope refinement and symmetric-weight norm test used in this revision. The original conservative pair-line proof remains frozen at SHA256 dbe81692a85a12c842704bb2b2a849d9da4c66afd00b256f7090bd6778a01f81. These are improvements to the numerical formation scale, not additional original-recovery claims.

The initial frame and short-dual preparation are the proved [Chapter 42](../../manuscript/advent-2026-working/COMPACT_CANONICAL_FRAMES_AND_JOINT_FOURIER_EQUATIONS.md) and [Chapter 35](../../manuscript/advent-2026-working/MODULE_GAUSSIAN_PREPARATION_AND_INDEPENDENT_SHORT_VECTORS.md) constructions. The inverse-frame identity and root-chamber endpoint mechanism were developed in [Randomized compact frames with unique root-carry chambers](RANDOMIZED_COMPACT_FRAMES_WITH_UNIQUE_ROOT_CARRY_CHAMBERS.md), published at commit 3c7aec3fed31d48eb388c8ee031699bc9e204f41, with reviewed source-draft SHA256 1edb9eb1cc528b79cad03d69f687764df5d3745fba391c279fdbb0684528a3e9. That source remains unchanged. Here the randomness is an exact bounded integral weight bank rather than its coefficient-Gaussian perturbation.

All work is analytical. No mathematical program, numerical experiment, test, build, repository edit, or Git mutation was performed.
