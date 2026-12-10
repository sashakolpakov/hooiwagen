# Ordinary summands of low-modulus sublattices and reflection incidence

Analytical companion, 10 December 2026. Root proposed the full intermediate-lattice family and the short-line divisibility test. The proof auditor supplies the scaled-dual preparation, ordinary-summand lifting and parameter accounting; the Socratic peer independently checked the principal-two stabilizer and lifting argument. This extends the coarsened common-action state, not the old unit-only extraction theorem. No mathematical programs, tests, builds or publication edits are used.

## 1. Actual input family and literal inherited preparation

Let L=Z^N have positive integral unimodular Gram G, with b(x,y)=x^tGy and q(x)=b(x,x). Acquire and verify once N independent w_i in L with original norms at most W=12N by the proved short-dual bootstrap. Its declared completeness/error budget is retained. Fix a numerical integer c>=1, and supply an actual lattice

    cL contained in K contained in L.                       (1)

HNF gives a canonical basis E of K, membership tests and an address; its entries can be bounded by c. Thus these data have polynomial bit height in N, log c and the original input height. No enumeration of [L:K], which may be c^N, occurs. All following costs charge numerical c.

Write K# for the dual in the ORIGINAL metric b, and define

    J=c^2 K#, with metric b/c^2.                            (2)

The inclusions in (1) give L contained in K# contained in c^-1 L. Consequently J is an actual sublattice of cL, hence of K. Its Gram in b/c^2 is integral: its pairings are the original pairings of vectors in cK#, which lie in L. Its dual in that metric is exactly K. Normal forms and rational linear algebra acquire its basis and Gram with polynomial original-bit cost.

The SAME vectors chi_i=cw_i belong to every K and have norm at most W in b/c^2. Therefore the existing Gaussian/class-state preparation theorem applies literally to the integral lattice J, with R=W^2 (increased to two if necessary), nu=4Nd, s^2=dR and s_*^2=dR(N+2d)/3. Its ideal state is the normalized positive Gaussian sum over full-row-rank nu-tuples Y in K with each scaled norm at most s_*. The source error is

    eta <= sqrt(3(nu+N+N nu) exp(-d)) + epsilon_G.           (3)

The tuple need only span rationally, not generate K. Canonical row HNF still gives Y=B_Y T_Y with B_Y a basis of the ENTIRE K. This distinction is essential below. The unknown normalizer is already handled by the proved preparation, without postselection.

## 2. A state hiding all ordinary orthogonal summands

Replace the old first label B_Y mod 2^kappa J by B_Y mod 2^kappa K, retaining its Gram in b/c^2 and T_Y. In the acquired basis E this first label is simply a matrix modulo 2^kappa. This replacement is reversible on the ideal support: multiply the first label by T_Y to get Y modulo 2^kappa K, compute the original readings b(y_j,w_i) modulo 2^kappa, and center them. Every physical y_j has norm at most c s_*, so the readings have absolute value at most c W s_*. Taking 2^(kappa-1)>c W s_* recovers all readings, then Y, B_Y and the discarded old label. The independent original frame supplies the exact coordinate solve. Invalid strings retain reversible work; approximate-state error cannot increase.

Use the concrete finite group

    Gamma_I=Mat_N(Z/2^(kappa-1)Z),
    X*Y=X+Y+2XY,

acting on the first label in K coordinates by I+2X and fixing the other labels. The exact hiding proof is the same support/Gram/HNF calculation: the stabilizer is the image of

    O(K)[2]={h in O(K): (h-I)K contained in 2K}.             (4)

One support overlap gives a genuine isometry of K, and any such congruent isometry permutes every cutoff tuple with unchanged positive amplitude. Level-four Minkowski injectivity proves label injectivity and injectivity of the finite stabilizer encoding. This argument does not require K to be unimodular, or its summands to have determinant one.

For clarity the new structural step is elementary. O(K) is finite. Reduction modulo four is injective on O(K)[2], and matrices I+2X modulo four form an additive elementary abelian group. Hence the elements of (4) are commuting involutions. For each such h,

    p=(I-h)/2

is an integral endomorphism of K, self-adjoint and idempotent. Conversely every integral orthogonal projector of K gives such an h. These projectors form a finite Boolean algebra with top I. Its mutually orthogonal atoms are exactly ALL indecomposable ordinary orthogonal summands of K. There are at most N atoms. The finite subgroup therefore has at most N generators and meets the first deeper central layer only at the identity.

These are precisely the hypotheses used in the proved central-character tensor conversion, binary Fourier sampling and unique-lift generator-recovery proof. That group-recovery proof transfers with Gamma_I and the new hiding state. Only the old concluding assertion about unimodular summands is replaced by the following exact lifting and ordinary Boolean extraction.

## 3. Exact projection lifting, failure safety and numerical cost

A genuine group output X represents -p modulo 2^(kappa-1) in K coordinates. Since chi_i=cw_i lies in K, compute the residues of p chi_i from X and E. Their original readings against w_j are integers and satisfy

    |b(p chi_i,w_j)| <= c W^2.

If 2^(kappa-2)>c W^2, centered lifting recovers these integers exactly. Solve the two independent-frame systems to recover p. For an arbitrary, possibly failed quantum output, carry out the same bounded solve and accept only if p^2=p, p^tG=Gp and E^-1 p E is integral. Every accepted matrix is therefore an ACTUAL ordinary orthogonal projection of K. Its entries have polynomial original-bit height, by the displayed reading bound and the original frame inverses.

Starting with I, refine by all accepted projections using pq and p-pq, discarding zeros. All accepted ordinary projections commute by Section2, so this always gives an orthogonal decomposition of K. With an incomplete list it is a coarsening of the unique true atom decomposition. On the group-recovery completeness event it is the full decomposition. Thus taking the longest list over repeated trials amplifies completeness safely. Actual component bases are acquired as pK by HNF, not by saturating their rational spans in L.

Here is a fully measured parameter selection. Choose integer d>=9+4 ln N, let S be an acquired integer upper bound on s_* with S<=s_*+1, and take kappa>=2 large enough that

    2^kappa >= 2dR,
    2^(kappa-1)>c^2 W S,
    2^(kappa-2)>cW^2.                                     (5)

The extra factor c in the middle inequality will also price cross-address reflection uniqueness. Put w=N^2+1, mu=N^2+ceil(log_2(16 kappa(N+1))) and T=2 mu w^(kappa-2). Increase d by doubling until the integer inequality

    3072(nu+N+N nu) T^2 <= 2^d

holds, recomputing (5), and set epsilon_G<=1/(32T). Since exp(-d)<=2^-d, (3) is at most 1/(16T). The subgroup proof then succeeds with probability at least 7/8. This finite parameter search has d=O(log^2(2Nc)) and kappa=O(log(2Nc)); indeed log T=O(log(2N)(log(2Nc)+log d)), which is dominated by a sufficiently large constant times log^2(2Nc). All comparisons can be performed with rational/integer upper bounds; no transcendental equality oracle is required.

The complete cost, including repetitions to failure epsilon, is

    (Nc)^(O(log(2N))) poly(beta_original, log(2/epsilon)),   (6)

with a fixed exponent on original bit height. The written K address is included. Polynomial register/circuit factors, normal forms, frame solves and all false outputs are charged. These circuits may be controlled by an address while retaining work and outcomes; this does not create a free clean occupancy oracle or a uniform successful-address distribution.

## 4. Every rank-one output has a useful original-length bound

Let an actual rank-one ordinary summand of K be Z(tz), where z is primitive in L and t is a positive integer. Put a=q(z). Unimodularity and primitivity give b(z,L)=Z. Its orthogonal projection sends cL onto (c/a)Zz, which must be contained in Z(tz). Therefore

    t a divides c.                                        (7)

In particular q(z)<=c. The primitive z is acquired from the component's actual generator by ordinary coordinate gcd. It is always a valid original word. If c<=mu(L), any rank-one component forces q(z)=c=mu(L) and t=1. Thus the acquired ordinary decomposition gives a correct shortest-word output on every address with such a component, without assuming that component was a unit in the original metric.

This statement does not claim that every intermediate lattice has a rank-one component. Higher-rank outputs are also genuine and can be processed separately at their actual dimension; no unpriced small-rank guarantee is inferred.

## 5. Shared odd-c action and the exact incidence projector

Now assume c odd and allow any acquired family of lattices satisfying (1). The basis B_J of (2) has odd determinant. The old mixed group is transported to the common Gamma_G by X -> B_J X B_J^t/c^2 modulo 2^(kappa-1). Coarsen the first label further to physical B_Y mod 2^kappa L. Condition(5) recovers Y, then B_Y and the HNF address K; consequently the ideal address-state embedding V is an isometry. The group action is physical multiplication by I+2ZG.

The cross-address kernel is one exactly when there is a rational b-isometry h:K->K' with the stated physical 2-adic action, and is zero otherwise. Such an h has c h integral, since h(cL) is contained in L. This denominator bound is independent of [L:K]. Common cutoffs and norms are preserved, so an overlap is a bijection of entire weighted tuple sets, including equality of their normalizers.

Let x be primitive with q(x)=c and g_x=-xx^t/c. Under (5), an overlapping isometry congruent to R_x=I-2xx^tG/c must EQUAL R_x: on any cutoff vector, c times each difference reading is an integer divisible by 2^kappa and has absolute value at most 2c^2 W s_*<2^kappa. The spanning tuple then determines the whole map.

For odd c, R_xK is again between cL and L precisely when

    x belongs to K, and b(x,K) is contained in cZ.          (8)

Indeed R_xK contained in L gives the second condition because x is primitive and two is invertible modulo c. Conversely cL contained in R_xK implies R_x(cL) contained in K, hence 2x in K by b(x,L)=Z. Together with cx in K and odd c this gives x in K. Under both conditions the projection onto Zx preserves K, so R_xK=K. Consequently

    V* Delta(g_x) V = sum over K satisfying (8) |K><K|.     (9)

This is an exact acquired incidence interface for any written family. It is NOT a supplied g_x, an address search, or a probability-free preparation of its range. The even-c statement is deliberately excluded: division by two in the last argument is unavailable, and integral reflections can transport different intermediate lattices.

For an odd PRIME p=c and W=K/pL a totally isotropic subspace of the nondegenerate finite quadratic space L/pL, condition(8) reduces simply to x mod p belonging to W. Thus isotropic rulings correlate the two conditions rather than treating them as independent tests. Their coverage still has an exact price. If maximal isotropic W are sampled uniformly, a fixed isotropic line belongs to W with probability

    1/(p^m+1) for N=2m+1,
    1/(p^(m-1)+1) for split N=2m,
    1/(p^m+1) for nonsplit N=2m.                            (10)

For completeness, a maximal isotropic space has (p^w-1)/(p-1) lines, where w is respectively m,m,m-1. Every isotropic line has the same number of maximal extensions: splitting off a hyperbolic pair identifies its orthogonal quotient with the fixed residual quadratic-space type. The number of nonzero isotropic vectors is respectively p^(2m)-1, (p^(m-1)+1)(p^m-1), and (p^(m-1)-1)(p^m+1). These counts follow by adding a hyperbolic pair: if a d-dimensional residual form has Z zeros, the extended form has pZ+(p-1)p^d zeros, starting with the anisotropic residual of dimension zero, one or two. Double counting line-space incidences proves (10). Small dimensions without isotropic lines have no address in this paragraph.

The classical uniform ruling sampler is also paid. Diagonalize the finite form by elementary elimination. A table indexed by a remaining-coordinate position and its residual quadratic value in F_p counts all completions, using O(Np^2) additions of O(N log p)-bit integers. Split nonzero isotropic vectors by their first nonzero coordinate, normalize that coordinate to one, and use these counts to sample a uniformly random isotropic line. Exact uniform integers of the requisite binary length have expected at most two rejection trials. Split off its hyperbolic pair and recurse in the orthogonal quotient. The resulting maximal space is uniform: each maximal space contains the same number of choices for its first line, and induction gives a uniform extension for each such line. All linear algebra and counting cost polynomial in N and numerical p. This is a classical sampler with its trial count charged, not a silently cleaned quantum address register.

Thus independent uniform ruling trials need their reciprocal probability times the declared logarithmic failure budget. Any deterministic cover must charge its actual size. This quantitative improvement in the incidence condition is not a quasipolynomial all-input hitting theorem, nor a limitation on other coherent conversions of the common states.

## 6. Dependency and scope boundary

The retained common-action predecessor is [commensurable short lines and common action class states](COMMENSURABLE_SHORT_LINES_AND_COMMON_ACTION_CLASS_STATES.md), historical private review SHA256 e18c6a4edd25e3c4596c9d59b3a08ff78c31e3fec471de88e5d32209c4019bc3, with FULL proof review126f2de5. It correctly distinguishes the coarsened principal-two stabilizer from old dual-to-primal unit extraction. The present Sections2-3 supply the new ordinary-summand argument rather than silently invoking that old conclusion.

Operative published predecessors in manuscript/advent-2026-working at base28f38ca are [GAUSSIAN_CLASS_STATE.md](../../manuscript/advent-2026-working/GAUSSIAN_CLASS_STATE.md), SHA256 f8b536304273aac77aa72a2893e0b81249a316bbd402d4eafc29c208b9d53d31; [SUBGROUP_RECOVERY.md](../../manuscript/advent-2026-working/SUBGROUP_RECOVERY.md), SHA256 347d96b0acdf1e0592159ed1a018ff1ca8cb6fa93ea0608db0384135cd33e1a5; and [DUAL_GAUSSIAN_BOOTSTRAP.md](../../manuscript/advent-2026-working/DUAL_GAUSSIAN_BOOTSTRAP.md), SHA256 46fa7ba3482be671128827f32d7525e044eba3ea6324162502c52e866badb63a. The Gaussian preparation and complete subgroup-conversion chapter were freshly read for this composition, with the full prior bootstrap/classical proof reviews retained. No primary theorem supplies the unknown reflection or the minimum-bearing address. Frozen predecessors and publication files remain unchanged.
