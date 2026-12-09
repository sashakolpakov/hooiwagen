# Fixed-5 high-precision Galois matrices recover a small original section

Analytical note, 2026-12-09. Root proposed tensor-vanishing/LLL recovery, its fixed-5 strengthening and the elementary field-Gram separation below; proof auditor and Socratic peer independently checked these arguments. The earlier 81-line slope-based version passed all four FULL saved-copy reviews and is preserved separately. This elementary revision has all four FULL private saved-copy reviews: PASS. All four FULL final repository-copy and exact README reviews: PASS. No mathematical execution.

## 1. Actual input and exact contract

Let n>=8 be dyadic, K=Q(zeta_(2n)), R=O_K, tau(zeta)=zeta^5, E=Fix(tau^2)=Q(zeta_8), and m=n/4. Let L be a written projective R-lattice of rank r>=1 with positive rational invariant metric q and ordinary dimension D=nr. An ordinary basis, Gram G and scalar marking suffice; rational linear algebra acquires a K-chart. No principal generator or free integral R-basis is assumed. Supply an UNSHIFTED rational cap B>0. The input-only choice B=min_i G_(i,i) is always available and contains every global minimum.

Fix one prime Q above5. Its residue degree is f=n/2; it is unramified and tau preserves it. Write O_a for its local ring modulo Q^a and sigma for the tau action. The sigma^2-fixed subring is the unramified quadratic ring of E at this prime, with residue field F25.

In the acquired K-chart choose an integer d>=1 clearing all coordinates of L, so dL is contained in R^r. Let G_F be the physical Gram of q in the standard power-basis coordinates on K^r. Give N=L tensor_R tau^2(L) the Hilbert tensor metric q_N, and let T_F be its physical Gram on the standard K^(r^2) power-basis coordinates. Both are positive rational matrices, of dimensions nr and nr^2, computed by rational trace/structure-constant arithmetic from the original invariant metric. Put eta=1/Tr(G_F^(-1)) and theta=1/Tr(T_F^(-1)). Then

    q(x)>=eta*5^j/d^2 for 0!=x in Q^jL,
    q_N(t)>=theta*5^b/d^4 for 0!=t in Q^bN.                 (1)

Indeed d x has a nonzero coordinate z in Q^jR, whose absolute field norm is at least 5^(fj). Arithmetic--geometric mean gives Tr(z bar(z))/n>=5^j. This trace norm is the squared Euclidean norm of its cyclotomic power-basis coefficients. The least eigenvalue of G_F is at least eta, proving the first bound. Since d^2N is contained in R^(r^2), the identical one-coordinate argument with T_F proves the second. No slope, tensor-stability theorem or tensor-module basis is required.

If B<eta/d^2, return empty. Otherwise choose J=ceil(log_5(B*d^2/eta)), the least positive integer b with 5^b>4n*2^(2D)*B^2*d^4/theta, and a=2J+b. Integer-power comparisons suffice. The matrices, d, eta and theta have polynomial original bit length, so a is polynomial in the original input height and cap height, with no numerical reciprocal in the running time.

Choose C=(c_1,...,c_r) in L whose classes form a basis of L/QL over F_(5^f), by greedy finite-field linear algebra on the ordinary generators. C is a LOCAL O_Q-basis of L_Q and a K-basis, not necessarily a global R-basis. Supply an r-by-r matrix Y over O_a in product frames C,tau(C).

The algorithm returns at most eight verified original nonzero words of grade <=B, or empty. If some x in L has 0<q(x)<=B and

    Y=lambda xi sigma(xi)^t mod Q^a,
    xi=C^(-1)x, lambda in (O_Q^(sigma^2))^*,                 (2)

one returned word has grade at most q(x). Unscaled products and global E-unit scalings are included; a LOCAL fixed-ring unit is enough. A winner-bearing Y therefore yields an original minimum. False matrices are fully priced and may contribute legitimate competitors; an output need not realize Y. No matrix supplier or coverage theorem is asserted.

## 2. Source content and at most eight local roots

Let j=max{t:x in Q^tL} for a true word. By(1), eta*5^j/d^2<=q(x)<=B and j<=J. In frame C the least coordinate valuation is j. The matrix in(2) has least entry valuation exactly2j, because its scalar is a unit and sigma preserves Q.

Compute the least truncated valuation of Y. Reject if all entries vanish, or if the minimum is odd or greater than2J. Otherwise set it equal to2j, form the actual L_j=Q^jL by HNF, put a'=a-2j>=b and Y'=5^(-2j)Y modulo Q^(a'). The vectors C_j=5^jC are a LOCAL basis of (L_j)_Q. Normalization is exactly the true product in this frame, without claiming C_j is a global basis.

Choose a unit diagonal h=Y'_(t,t), or reject. A true primitive product has one. Put v=Y'_(bullet,t)/h, with v_t=1, and check Y'=h v sigma(v)^t. Reject a failed check. Set rho=sigma(h)/h. For a true pivot coordinate z,

    rho=delta sigma^2(z)/z,
    delta=sigma(lambda)/lambda in O_(a')^(sigma^2),
    delta^m=product_(i=0)^(m-1) sigma^(2i)(rho).              (3)

The product lies in the fixed quadratic subring also for false unit h. Test its equation D^m=Norm(rho) on all24 nonzero elements of F25. There are at most gcd(m,24)<=8 roots. Since m is dyadic, they are simple modulo5 and each has one Hensel lift in the fixed quadratic ring to precision a'. This lists all unit roots, without enumerating a principal-unit kernel.

## 3. Branch lattices and pair tensors

For each lifted delta put kappa=rho/delta. Define the homogeneous Z-lattice Lambda inside L_j by xi=C_j^(-1)x and

    xi_i=v_i xi_t mod Q^(a') for all i,
    sigma^2(xi_t)=kappa xi_t mod Q^(a').                     (4)

These are Z-linear congruences in a written unramified ring. Exact kernels/HNF construct Lambda with its original metric and coordinate lifts. It contains 5^(a')L_j and has full ordinary rank D; it need not be an R-submodule. Every true word survives its delta branch.

For any x,y in this SAME Lambda,

    Delta(x,y)=x tensor tau^2(y)-y tensor tau^2(x)
       is in Q^(a') (L_j tensor_R tau^2(L_j)).               (5)

Use frames C_j,tau^2(C_j). The local coordinates of x,y are z v,z' v, and their tau^2-images are kappa z sigma^2(v),kappa z' sigma^2(v); their tensor difference vanishes. Globally the difference already belongs to the actual tensor module, so local divisibility gives(5). Using one untransported frame in both factors would not justify this identity.

## 4. Separation and the LAST-pivot prefix

The actual tensor module N_j=L_j tensor_R tau^2(L_j) is contained in N with the same physical metric. Thus every nonzero tensor in(5) belongs to Q^(a')N and, by the elementary field-Gram bound(1), has grade at least theta*5^(a')/d^4. This estimate applies uniformly to every false branch as well as true ones.

Writing H_eta[x] for the local squared norm, nonnegativity gives av_eta H_eta[x] H_(eta tau^2)[y]<=n q(x)q(y). The Hilbert tensor triangle inequality therefore gives q_N(Delta(x,y))<=4n q(x)q(y).

Run exact 3/4-LLL on Lambda in the ORIGINAL rational Gram. Let d_i be the squared Gram--Schmidt lengths, and k the LAST index with d_k<=B. If none exists, this branch contains no nonzero through-B word. Every through-B word lies in the rational span of b_1,...,b_k: its highest nonzero coefficient at i>k would contribute at least d_i>B. For i<=k, adjacent LLL inequalities give d_i<=2^(k-i)B. Size reduction then gives q(b_i)<=2^(D-1)B; the weaker 2^D B is enough. Thus

    q_N(Delta(b_i,b_j))<=4n*2^(2D)B^2
        <theta*5^b/d^4<=theta*5^(a')/d^4.                  (6)

Every pair tensor is zero. Fix a nonzero prefix vector z. Equality z tensor tau^2(y)=y tensor tau^2(z) first forces y=c z over K, then tau^2(c)=c. The entire prefix is therefore contained in zE and has ordinary rank at most four. It contains every true through-B word on this branch. An arbitrary first LLL vector is not asserted to be a minimum.

## 5. Cost, readout and antecedents

For a nonempty prefix, form zE in original coordinates, intersect it with ORIGINAL L by HNF, and solve exact ordinary SVP in dimension at most four. Keep a nonzero answer only after original membership and q<=B checks. Enlarging from Lambda to L intersect zE is intentional: a cheaper original competitor suffices. A true branch contains x and hence returns a word no longer than x. All at most eight branches, including invalid matrices, empty prefixes and over-cap section minima, have bounded work.

The complete algorithm is deterministic classical polynomial in n,r and the original written input, including B and Y. Field-chart denominator clearing, the nr-by-nr Gram, the nr^2-by-nr^2 tensor Gram and their inverse traces use polynomial rational arithmetic; a has polynomial original bit length and numerical size. Factor the cyclotomic polynomial over FIXED F5 and Hensel-lift its coprime factors, using deterministic polynomial bit arithmetic. Frame selection, fixed-quadratic norms,24 residue tests and simple-root lifting are polynomial. Congruence indices are stored by HNF, never enumerated; their logarithms are O(Dna). Local frames, bases, restricted Grams and LLL outputs have polynomial original-coordinate heights. Fixed-dimensional exact SVP retains a fixed original-height exponent. No Linnik prime search, quantum factoring, tensor-slope theorem, canonical-filtration call, recursive height growth or scan through 5^a occurs.

This is an UNSHIFTED norm theorem. A translated objective can use fixed-dimensional CVP on the recovered section only after an explicit homogeneous containing lattice and enclosing unshifted norm cap have been supplied and the precision recalculated. A translated radius alone does not justify the LLL-prefix step. No such extension is required for(2).

The exact last-pivot bound is inherited from the published [GRAM_LLL_ORBIT_CHART_NORMALIZATION.md](GRAM_LLL_ORBIT_CHART_NORMALIZATION.md) and [NORMALIZATION_AND_RIGIDITY_CONTINUATION.md](NORMALIZATION_AND_RIGIDITY_CONTINUATION.md), tracing to [ISOLATED_AFFINE_RENEWAL.md](../../ISOLATED_AFFINE_RENEWAL.md). [PROJECTIVE_RESIDUE_DESCENT.md](../../PROJECTIVE_RESIDUE_DESCENT.md) already isolates a finite local line using a twisted double and then intersects a small fixed-field section. These operative arguments were reread. The concurrent, unpublished and unbundled manuscript `research-audits/dyadic-single-row/GALOIS_TENSOR_READOUT_WITHOUT_NORM_ALLOCATIONS.md` (reviewed SHA256 `04ebea28fd26693128672312747277d997f848f88a8e63f8016f22577cf35063`) supplies the field-matrix normalization and degree-four readout idea as attribution only; every needed local-to-section argument is reproduced above. The new composition uses a high-precision LOCAL matrix, content normalization and tensor separation to obtain that section by ordinary LLL, without a field-valued matrix lift or an enumeration of the growing local norm-one kernel.

The preserved, independently reviewed 81-line antecedent used [Bost--Chen, Theorem A](https://webusers.imj-prg.fr/~huayi.chen/Recherche/bost_chen.pdf) for a sharper slope-based analytical threshold. The present field-Gram proof replaces that dependency entirely. Constant-dimensional exact optimization uses [Micciancio--Voulgaris](https://doi.org/10.1137/100811970), or standard fixed-dimensional exact lattice/ellipsoid methods. Prior search also found the unpublished, unbundled `research-audits/dyadic-single-row/ADELIC_BRACKETS_FOR_SIMULTANEOUS_CONGRUENCES.md` and `research-audits/dyadic-single-row/RECONSTRUCTING_A_COMPLEMENTARY_LINE_FROM_HERMITIAN_MATRICES.md` as related precision/LLL comparisons, not dependencies, but no exact duplicate of this local-matrix-to-section theorem. Supplying a useful Y at the required precision remains a separate acquisition obligation.

All four FULL private saved-copy reviews through (6), Sections 1–5: PASS. All four FULL final repository-copy and exact README reviews: PASS. The earlier 81-line version remains preserved with all four FULL PASS verdicts. No numerical replay.
