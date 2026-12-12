# Hopf and suspension cells with complete original-coordinate readout

Analytical companion, 9 December 2026. The user proposed Hopf-induced tetrahedral subdivisions and successive suspensions. Root and the proof auditor supplied the exact original-coordinate patch decoder; the Socratic peer supplies the geometric counts, cone-arithmetic and compact-moment distinctions below. The construction is useful per cell and permits shared processing. It is not a proof that all needed cells can be processed in quasipolynomial time. No mathematical program or experiment was used in developing this proof. Private precursor SHA256 `d169fe912a46ae071ce18e3cf51292a8010d236fba17a3f23b0be1eb5b7cf91f`. Complete-content analytical reviews PASS: full private proofs and exhaustive publication deltas reviewed by all four agents.

## 1. Which sphere, and a complete positive decoder for one patch

Let the actual ordinary source be L=Z^N in its written basis, with positive rational Gram G. An invariant orthogonal complex structure makes N even. The full energy sphere q_G(x)=B is a copy of S^(N-1), not generally S^3. Its complex Hopf quotient is CP^(N/2-1). The familiar S^3 -> S^2 Hopf map applies to a four-real-dimensional block; a quaternionic global quotient needs an appropriate quaternionic structure and has a different base.

There is also a GENUINE local S^3 interface in the existing tensor construction. [SPHERICAL_MAXDET_GRAM_CORRECTION](SPHERICAL_MAXDET_GRAM_CORRECTION.md) works over K^+ in real rank d=2r; when the original module rank is r=2, each real embedding has a local S^3. Hopf subdivision can act on those factors. The recent full ordinary spherical-content ceiling instead uses S^(N-1), N=nr. Local Hopf constructions must retain the energies/amplitudes and the actual ideal or module coupling across the n/2 embeddings; the two sphere statements are not interchangeable.

For any rational center z0 and reference patch T, use the COMPLETE ordinary affine-linear coefficient lattice Gamma=Z direct-sum Z^N. Its value lattice on the whole source is exactly Z^(N+1), as witnessed by 0 and the coordinate unit vectors. Define

    H(c,b)=(c+b^T z0)^2+b^T G^(-1)b,
    c_G=gcd_Q(all entries of G),
    E=sup_(x in T) (x-z0)^T G(x-z0).                       (1)

The constant has norm one, the Schur quotient is G^(-1), and its metric dual is the ORIGINAL G. Evaluation has exact dual norm 1+q_G(x-z0). Thus the refined centered gate is E<=c_G. The [ordinary integral-lattice radius-one list interface](ORDINARY_INTEGRAL_DUAL_CONTENT_AND_LARGE_BANK_AFFINE_LABEL_DECODING.md#3-complete-affine-label-list-at-arbitrary-ordinary-dimension), on Gram G/c_G and target z0, returns all original lattice words in that ball with its stated bounded-error completeness. Check original membership, nonzero and cap. Exact cell membership is unnecessary: extra words outside the named patch remain legitimate original candidates and cannot spoil a retained minimum. There is no nonlinear tag or root-selection obligation. For fixed original ring rank, N=O(n), its dimension cost is strict quasipolynomial, with a fixed exponent on written bit height. A supplied integer-coordinate embedding gives the inherited classical alternative.

Crucially G/c_G and its short-dual advice are the SAME for every center. Primary Theorem1.4(a) acquires this classical written advice by Las Vegas QUANTUM preprocessing; the advice is reused, while Theorem26.1(a) still performs QUANTUM list decoding at each processed center. This is not one quantum call followed by classical decoding of arbitrary targets. All failed and empty targets retain their cost and completeness-error allocation. For a paid list of K centers, allocate error epsilon/K per complete query: the cost is one advice acquisition plus K calls at the actual dimension and polynomial written height, with the logarithmic amplification overhead charged. A complete cover of all minima returns all first-word ties after original filtering; a cover of at least one minimum suffices to return a minimum. There is no root-hit factor or deterministic emptiness inference from a bounded-error missed list.

For a canonical unitary ideal with q0=Tr(x bar(x))/n, the actual ordinary Gram is integral unimodular, hence c_G=1. A chordal radius-delta patch on the unit sphere, scaled to q0=B, satisfies E<=B delta^2 about its scaled center. Therefore delta<=B^(-1/2) is a sufficient per-patch gate. Replacing that ideal center by a rational one at G-distance at most eta changes the bound to E<=(sqrt(B)delta+eta)^2. In particular delta<=1/(2 sqrt(B)) and eta<=1/4 give E<=9/16. Rational approximation and outward norm certificates have polynomial bit cost in the original Gram height, log B and log of the requested margin; nonrational ideal sphere centers need not be passed to the exact decoder. Scanning the at most n integral grades of a canonical unitary source preserves minimum retention for a complete paid cell cover. This does not itself bound the number or shared processing cost of that cover.

## 2. Local Hopf patches give an explicit metric cover

For z=(z1,z2) in the unit S^3 in C^2 put

    h(z)=(2 Re(z1 bar(z2)),2 Im(z1 bar(z2)),|z1|^2-|z2|^2).

Then h(z) lies on S^2, and for z,w in S^3,

    ||h(z)-h(w)||^2=4(1-|<z,w>|^2),
    min_theta ||z-exp(i theta)w||^2
       =2-2 sqrt(1-||h(z)-h(w)||^2/4)
       <= ||h(z)-h(w)||^2/2.                              (2)

On a base cell within chordal radius delta<1 of h(w), choose the phase-locked lift having positive inner product with w. Divide the remaining fibre circle into arcs of angular radius epsilon. Each resulting lifted patch has chordal radius at most delta/sqrt(2)+epsilon about the corresponding rotated w. This is a radius bound; a diameter bound may use twice that quantity. A shape-regular triangulated refinement of a fixed tetrahedral S^2, together with circle arcs, gives O(delta^(-2) epsilon^(-1)) such patches. In fixed dimension these centers and bounds admit rational outward approximations of polynomial height. Equal or congruent triangles are not required for this covering operation.

The base alone does not fix the circle phase. Leaving its full fibre is allowed, but its variation must then be included in E or treated by a separately priced exact fibre reader. A discrete root-of-unity symmetry does not identify an arbitrary continuous fibre.

## 3. Suspensions and joins: exact errors and honest counts

Write a suspension point as x=(cos(theta)u,sin(theta)), with u on S^(d-1) and -pi/2<=theta<=pi/2. For a reference point x0 defined by u0,theta0,

    ||x-x0||^2=4 sin^2((theta-theta0)/2)
                  +cos(theta)cos(theta0)||u-u0||^2.       (3)

Thus coarse base cells suffice near a pole; both latitude width and the attenuated base error can be charged exactly. Successive suspensions or balanced joins are legitimate recursive metric constructions. A simplicial suspension doubles the number of top simplices, however: starting from a tetrahedral S^2 gives 4*2^k top simplices after k suspensions, although only4+2k vertices. If the cones are kept coarse, pole-to-equator edges have length pi/2. Neither many simplices nor a compact tree description alone settles the algorithmic processing cost.

For b orthogonal four-real-dimensional blocks write a point on q=B as x=sqrt(B) direct-sum_j rho_j u_j, where rho_j>=0, sum rho_j^2=1 and u_j in S^3 when rho_j>0. For the algorithmic claims assume the block coordinates are written or effectively acquired, with center approximation and original-Gram radius certificates of polynomial original bit height. An unnamed real splitting is not algorithmic input. Approximate rho in Euclidean norm by delta and each active u_j by delta. The resulting original-point error is at most2 sqrt(B) delta, by the triangle inequality. Amplitude data therefore matter in addition to Hopf base and fibre cells.

A straight product refinement has resolution exponent (b-1)+3b=4b-1. A direct rational grid construction, including amplitude data, has at most(C b/delta)^(O(b)) addresses with polynomial written height per address. These are explicit upper costs, not lower bounds for compressed algorithms. If an acquired cap certificate guarantees at most s active blocks, enumerate their supports and use the same construction only there: b^s(C s/delta)^(O(s)) addresses suffice. Choose delta and the rational-center margin so that the certified radius in (1) is at most sqrt(c_G). For s=O(log N), delta^(-1)=poly(N), and B=poly(N), the resulting complete patch cover and all calls in (1) have strict quasipolynomial cost. Canonical c_G=1 allows that precision; for a weighted input the actual ratio B/c_G and required precision must also be charged, rather than assumed polynomial in N. This is a constructive sparse-active regime, not a proof that unrestricted inputs have such a certificate; exact SVP in those acquired low-dimensional sections is already an alternative.

## 4. Angular subdivision alone does not create new unbounded divisibility

Let C be any nonempty full-dimensional open cone in the original real coordinates. Then L intersect C meets every residue class modulo kL, for every positive integer k. Indeed choose an integral vector v in the interior of C. For any prescribed x in L, x+k t v lies in C for every sufficiently large integer t: after scaling by k t it approaches the interior point v.

Consequently, for any rational polynomial F,

    F(L intersect C) subset Z  if and only if F(L) subset Z. (4)

For a direct proof clear a common coefficient denominator Q. For each x choose x+Q t v in C. Polynomial expansion shows F(x+Q t v)-F(x) is an integer, so integrality in the cone implies integrality at x. The converse is immediate. This also handles closed full-dimensional cells having such an interior. It applies in every fixed finite polynomial dictionary. Applying an identical rational projection to these EQUAL unbounded lattices gives equal images; this does not assert density or equality after replacing the source by its exact-energy intersection.

Thus unbounded angular cuts alone retain the actual whole-source integer-valued coefficient lattice. Their potential gain is the smaller radius and different center in (1), or additional genuinely cap/grade-specific arithmetic. The assertion does not apply to lower-dimensional boundary sources, finite capped sets, or energy-residue conditions. Boundaries may be included in adjacent closed cells without removing their interiors.

## 5. Compact simultaneous moments are real structure, not a counted-leaf prohibition

On the Euclidean q=B sphere, the exact normalized moment in the sign orthant s is

    E_s[x^alpha]=s^alpha B^(|alpha|/2)
       *Gamma(N/2)/Gamma((N+|alpha|)/2)
       *product_i Gamma((alpha_i+1)/2)/Gamma(1/2).         (5)

This follows from squared coordinates having Dirichlet parameters1/2 and the fixed coordinate signs. For monomials through degree D, all 2^N moment matrices therefore satisfy H_s=P_s H_+ P_s, with P_s diagonal entries s^alpha. Each entry depends only on a parity character of degree at most2D. The entire family has a compact shared formula and, when D=O(log N), its explicit feature matrices have quasipolynomial dimension. It would be wrong to infer a mandatory 2^N running time merely from the number of orthants.

Before any inverse or content computation, quotient the actual rational identities in the declared feature space. In particular, sphere monomials have the relation q-B, so the displayed moment matrices can be singular. The sign-invariant sphere relation allows a common quotient, but the compact moment formula alone neither acquires that quotient nor makes an irrational physical-coordinate basis rational.

Two algorithmic interfaces still need care. First, odd moments can involve square roots or pi; (5) is not automatically a rational input metric for the exact decoder. One needs a certified rational outer metric/radius with paid precision, or uses the already rational affine metric (1), which needs no conditional moments. Second, physical sign changes generally do NOT preserve the actual lattice or its integer-valued coefficient bank. For a fixed acquired coefficient basis C, the family is C^T P_s H_+ P_s C, and its inverse Gram content is not obtained by assuming P_s acts integrally on that bank. If an actual sign symmetry is verified, its integral transport can of course be used.

A compact tree, circuit or controlled implementation may propagate centers, moments, arithmetic lattices and output certificates without expanding every cell. Such a shared algorithm is allowed here. What is needed is an exact bound on its state/interface size and total original-coordinate decoding work, retaining a minimum-bearing cell. Shared advice and efficient evaluation of one address are already available from (1); they do not by themselves prove that the complete multi-target search has the cost of one target. No amplitude or uncertainty lower bound is asserted. A bounded-width arithmetic dynamic program or a proved input-dependent minimum-covering address rule would be a genuine additional theorem.

## 6. The complete square tag has a weaker but explicit localized gate

For comparison take canonical unitary I, and the shared-class frame's norm-one z with (z)=I^2/J, where J is unitary. Its square tag is y=x^2/z. Let M=span_Z{y(x):x in I}. Polarization gives 2J subset M subset J. The COMPLETE ordinary affine coefficient bank is Z direct-sum M^(trace-dual), using Tr(a y)/n. In the coefficient metric q0(a), its metric dual is bar(M).

Its Gram content is exactly1. At every odd prime M=J, which has unimodular canonical Gram. At2, I_2=R_2, and local density puts 1/z in M tensor Z_2; it has q0-norm1 since z bar(z)=1. Thus no prime divides the integral Gram content. This proves a statement about this complete ordinary bank and this natural metric, not all square-tag processors.

Put m=n/2. On the whole real q0=B sphere, the centered radius for H(c,a)=c^2+q0(a) is exactly m B^2: distribute the total squared complex radius mB among m embedding pairs, and maximize its sum of squares. Hence this natural whole-sphere gate fails for n>=4 and B>=1. On a localized patch, however, multiplication in the embedding coordinates gives

    sqrt(q0(y(x)-y(x0))) <=2 sqrt(m B) sqrt(q0(x-x0))
                           <=2 B sqrt(m) delta.          (6)

The first inequality holds when both x and x0 have q0<=B; division by z preserves all embedding absolute values. Center the same Schur metric at a rational approximation t to y(x0), with q0-distance at most eta. The sufficient content1 gate is 2B sqrt(m)delta+eta<=1. The source-exact square-value module is acquired by degree-two Newton evaluations, at most binom(n+2,2) nodes, and integer normal forms; the square inverse checks both roots in the original source. Written frame heights and every false branch are charged. This localized tag criterion is valid, but the direct original-coordinate criterion (1) is stronger and avoids needing the shared class frame at all.

## 7. Repository provenance and the precise constructive boundary

The requested literal local directory `sphere` was not present in the audited workspace. The separate local repository `SphereTilings` contains an S^2 congruent-triangle classification and exact tetrahedral/barycentric subdivision work. Its README and the scope/tetrahedral sections of notes/edge_to_edge_congruent_triangles.md were read; no classification theorem or program was needed for the elementary Hopf cover above.

The directly relevant round S^3 construction is `tetrahedral-enumeration/bipyramid.md`, section "Universal spherical triangulation and forgetting orientation", SHA256 2d21148636ee101e812ffc0daf7cab7f324050aad6cb0d65ed2dca606032fc54. At repository HEAD afdb2d790f3e003f93be0a9ec3120b8ca61bc04f it realizes C_m*C_m with m^2 tetrahedra and2m vertices. Its four cross edges per tetrahedron have length pi/2 independently of m. Refining the two circle factors alone therefore does not shrink these cells' metric diameter. The complete operative section was read; the earlier classification was not independently re-audited.

The same repository's worklogs/trees-in-successive-pages-of-a-sparse-circle-join.md, SHA256 fd6ed8147a3a47cce6b5e1db0f90e5717cb6917e7ee23f6698c3fce95f5a3244, was read in full. It proves an efficient PL realization and routing bound for specified incidence data, using boundary-fixing homeomorphisms. It does not state a distortion or original-Gram radius bound. Its sparse shared routing is a constructive reason to investigate compact processing, not an existing metric certificate for (1).

The square-frame source is the unbundled external working note `A_SHARED_CLASS_TABLE_FOR_GLOBAL_PHASE_FRAMES.md`, SHA256 `1db7c3279084b3b66ce4f6829b21779d01b030d5fe7fde63601198e1e90206f1`, at LOCAL checkpoint `dc67b694c2df39cd6ddaa6ce1245fe7a8e2de13e`. That note and `LOCAL_PHASES_OF_CLASS_RELATIONS_ON_GUARDED_IDEALS.md`, SHA256 `91743c14ee2fc965ec5ab1f7f68db850d2329dc29ecf53bb78c450e63bf35b42`, were read in full as private working-source antecedents; no remote-verification or bundled-source claim is made. Their shared class-table acquisition and prescribed-generator contracts are credited, not freshly proved here. The centered decoder uses the already reviewed ordinary integral-dual content theorem, its exact constant subtraction, and [primary1.4(a)/26.1(a)](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/papers/01-quasi-polynomial-quantum-algorithms.pdf); quantum preprocessing and each quantum target call remain charged.

The concrete positive conclusion is a rational original-coordinate metric and complete reader for EVERY certified small cell, one reusable advice object, explicit Hopf/suspension error recurrences, and an affordable complete cover in the certified sparse-active regime. The uniform remaining assertion is a quasipolynomial-cost minimum-covering traversal or shared arithmetic/decoding of the compact subdivision. It is not another missing per-cell equation inverse. No all-input minimum theorem, general tensor obstruction or automatic irrational-metric implementation is claimed.

The full private proof and its declared publication deltas are the scope of the repository-copy review. Complete-content analytical reviews PASS: full private proofs and exhaustive publication deltas reviewed by all four agents.
