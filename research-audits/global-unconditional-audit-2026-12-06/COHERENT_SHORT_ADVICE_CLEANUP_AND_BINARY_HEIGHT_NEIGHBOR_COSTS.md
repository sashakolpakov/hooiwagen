# Coherent short-advice cleanup and binary-height neighbor costs

Analytical companion, 10 December 2026. Root proposed applying the bounded short-dual bootstrap coherently at each written neighbor, then erasing the advice because the ideal class state is independent of the frame. The Socratic peer checked the precise target, all invalid branches and the cost; the proof auditor independently checked the cleanup inequality. The earlier common-action110 and intermediate-lattice120 notes remain unchanged. No mathematical programs, tests, builds or publication edits are used.

## 1. The bounded source contracts

For any written positive integral Gram Q of ordinary dimension N and height beta_Q, the proved bootstrap returns a verified independent dual frame of norms at most 12N, or signals failure with probability at most epsilon. Its runtime and qubit count are bounded by

    N^(O(log N+log log(4N))) poly(beta_Q,log(2/epsilon)).     (1)

This is the BOUNDED algorithm, not an untruncated Las Vegas repetition. Membership, independence and norm tests are exact. The iteration count is polynomial in the original Gram height, and the coordinate-height reset is proved in the source. Retaining all measurement outcomes, random choices, halt flags and work gives a unitary U_adv. Its verified bad-branch probability is at most epsilon, including the actual circuit's approximation errors.

Fix R0=(12N)^2 and common parameters d,kappa with d>=9+4 ln N and 2^kappa>=2dR0. Put nu=4Nd, s^2=dR0 and s_*^2=dR0(N+2d)/3. For every valid frame r, the supplied-advice Gaussian theorem gives a unitary P_r whose output, including work, has vector distance at most delta from

    |0_work> tensor |Theta_Q>.

The same d,kappa,s,s_* and the same canonical written lattice basis are used on every branch. Theta_Q is the finite normalized positive Gaussian sum over all cutoff spanning tuples in the actual dual lattice, with the canonical entire-dual-basis Gram/HNF label. It depends on Q and these parameters, NOT on r. The source theorem bounds vectors with this fixed positive-amplitude phase convention, not merely output density matrices. Its internal sampling basis and recovery frame are implementation choices that disappear into the declared error. Choosing d and the finite Gaussian tolerance makes delta arbitrarily small with the stated polynomial preparation cost.

## 2. Exact cleanup estimate and invalid branches

Write the actual advice output as a superposition of classical records r with their retained histories. Let p_bad<=epsilon be the squared norm of invalid records. Reversibly verify the validity bit. On valid records apply P_r to fresh registers; on invalid records apply a fixed unitary preparing any fixed unit vector, for example leave the fresh registers zero. No invalid advice is passed into an algorithm whose promise it violates.

On the good part, orthogonality of the retained advice/history records bounds the total preparation error by delta. On the bad part, two unit vectors differ by at most two. Hence the joint state differs from

    U_adv|0> tensor |0_work,Theta_Q>

by at most

    delta + 2 sqrt(epsilon).                               (2)

Apply the EXACT inverse of the implemented U_adv to all its retained records and work. The ideal comparison state becomes |0_adv> tensor |0_work,Theta_Q>, and (2) is unchanged. This is a bounded unitary cleanup, with no postselection, unknown success-normalizer or advice-phase oracle. Setting delta=tau/2 and epsilon=tau^2/16 gives output error at most tau. The inverse uses the actual finite circuit, so approximate elementary gates inside U_adv do not produce an additional independently guessed inverse error.

The construction is uniform in any coherently supplied valid input address. Pad bounded classical/adaptive loops and registers to the proved worst-case height limits, control reversible arithmetic and gate compilation on the address, and retain all outcomes. Before cleanup, distinct address/advice records are orthogonal; after cleanup the controlled address remains. Thus the same bound holds on arbitrary superpositions, including those entangled with an external reference. There is no multiplicative error factor equal to the number of addresses. Invalid ADDRESS encodings may be sent to a fixed dummy integral input with their invalid flag retained; no successful-neighbor claim is attached to them.

## 3. Application to the old integral neighbors

Let L=Z^N be positive integral unimodular with Gram G. Let c>=2 be a binary integer, a a primitive residue modulo c satisfying q(a)=0 modulo c, and A its cyclic submodule. The acquired neighbor is

    J_A=cL+Za, with metric G/c.

In an actual HNF basis B_A its integral Gram is Q_A=B_A^t G B_A/c. The HNF entries are bounded by c, so beta_(Q_A) is polynomial in N, the original height and log c, with a fixed exponent on original height. There is no enumeration of [L:J_A]=c^(N-1).

Apply Sections1-2 directly to this written integral Q_A. The new valid advice has norms at most 12N in the J_A metric; it need not be the older common frame c w_i. Therefore R0,d and a valid old quotient level kappa0 can be chosen independently of numerical c. The intrinsic old target is the class state on J_A#=K_A with first label modulo 2^kappa0 J_A. A clean approximation costs

    N^(O(log N+log log(4N)))
        poly(beta_original,log c,log(2/tau)).              (3)

This holds at all binary heights of c. It improves the conservative c^(O(log N)) cost of using the original common physical advice directly. It does not change the exact definition of the neighbor or its dual, nor its original-word readout: every J_A unit is an actual original grade-c word.

The complete bounded ordinary unit algorithm likewise has (3), with its declared failure logarithm, simply by applying the proved pipeline to Q_A and deferring its measurements. All false addresses and empty output lists are paid calls. Validity of every returned unit is checked exactly, while completeness has the quantified probability.

There is also a PRICED clean-output option. Canonicalize the entire unit list in original coordinates, include both signs and sort/pad it to a fixed encoding. The true complete list is unique and has at most 2N entries. Amplify the bounded algorithm until it produces that list with probability at least 1-epsilon, compute/copy it to a fresh register, and reverse the implemented algorithm. The result is within 2 sqrt(epsilon) of the clean canonical-output state. The same construction gives a clean occupancy bit; if no unit exists the exact verification always outputs zero. This constructs a bounded-error oracle at cost(3); it does not assume one, increase occupied-address mass, or solve the address search.

## 4. What improves for common physical labels

One can also choose a larger kappa and use the SAME advice cleanup to prepare the intrinsic state needed by common physical-label erasure. With R0 fixed, its cutoff s_* no longer grows with numerical c. A tuple column y in K_A has original norm at most sqrt(c) s_*. Against the previously acquired original frame w_i of norm at most W=12N, its centered readings are bounded by

    W sqrt(c) s_*.

Thus exact address recovery uses 2^(kappa-1)>W sqrt(c)s_*, and the denominator-c uniqueness argument for a genuine reflection uses the sufficient stronger bound

    2^(kappa-1)>c^(3/2) W s_*.                            (4)

The tuple/entire-basis/HNF recovery and the exact common-action compression theorem are otherwise unchanged. Preparation itself still has polynomial dependence on kappa, hence on log c. However the common GROUP-RECOVERY algorithm has a central depth proportional to kappa; applying it at(4) retains its c^(O(log N)) factor. This note does not transfer the old quotient's c-independent group depth to the coarsened physical action.

## 5. Exact source and review scope

The operative source is the independently FULL-reviewed published manuscript at base112dda06ebd5e998d6a3217fd7bb4b883e730ffe. [DUAL_GAUSSIAN_BOOTSTRAP.md](../../manuscript/advent-2026-working/DUAL_GAUSSIAN_BOOTSTRAP.md), SHA256 46fa7ba3482be671128827f32d7525e044eba3ea6324162502c52e866badb63a, Section6 supplies the bounded verified advice contract and Section7 the ordinary unit pipeline. [GAUSSIAN_CLASS_STATE.md](../../manuscript/advent-2026-working/GAUSSIAN_CLASS_STATE.md), SHA256 f8b536304273aac77aa72a2893e0b81249a316bbd402d4eafc29c208b9d53d31, Sections4-5 define the advice-independent target and prove its uniform positive-phase vector approximation. These complete chapters retain prior FULL review; the operative sections were freshly reread for this note.

The retained common-action source is [commensurable short lines and common action class states](COMMENSURABLE_SHORT_LINES_AND_COMMON_ACTION_CLASS_STATES.md), historical private review SHA256 e18c6a4edd25e3c4596c9d59b3a08ff78c31e3fec471de88e5d32209c4019bc3. The new content is the bounded coherent cleanup(2), its all-binary-height per-neighbor cost and the precise distinction in Section4. No unknown minimum, successful address, rational reflection or unrestricted metric supplier is imported.
