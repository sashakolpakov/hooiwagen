# Non-envelope profile acquisition with unbounded weight distortion

Alexander Kolpakov — Advent 2026

Analytical corollary, 10 December 2026. This combines the source-computed ideal-intersection idea from DENSE_WEIGHTS_ON_HIDDEN_OVERIDEALS_FROM_THE_PROFILE_IDEAL.md with the charged prescribed-norm algorithm and the hidden-cohort construction. The ideal identity and fixed-cap probability extension are proved below; their frozen predecessor notes serve as provenance, not as unavailable proof dependencies. It gives a larger metric family than any fixed condition-number bound, without supplied phases, weights, prime sites or an envelope. The ideal identity holds for every orientation; shortest-word recovery uses a separately established good event. No mathematical program, experiment, test, or build was used in deriving or reviewing this proof.

## 1. The inherited family and the additional profile conditions

Use the hidden cohort setup of [HIDDEN_TOWER_ORIENTATION_SVP.md](../../HIDDEN_TOWER_ORIENTATION_SVP.md) at fixed parameters. Write K_l=Q(zeta_(2d_l)), d_l=n/2^l, and s=floor(a log_2 n). Explicitly choose fixed rational 0<b<1/2, c=2^b and theta=b/(1/2+b), with rational 0<a<1 and a(2b+theta)<1. For any desired fixed gamma<2/3 these parameters may additionally satisfy 2ab>gamma. The coefficients of all cohorts satisfy the uniform assumptions of that construction: distinct completely split rational primes n^4<p<=n^{L_p} for one fixed L_p, and cohort products

    c_l=exp[(1/d_l) sum_(p in cohort l) log p]

with c<=c_l<=c exp(O(log n/d_l)) and suffix logarithmic overshoot O(log n/d_s), hence uniformly below a fixed c_*<sqrt(2), for all sufficiently large n. A selected prime of K_l, or its conjugate, extends to K_0. Their product is A. The original source in its hidden chart is A^-1; M=(NA)^(1/n), so its unweighted squared scale is M^-2. No online operation below uses the prime list, its levels or sites, or D=A bar(A).

Fix rational constants C>=1 and 0<delta<1. Allow an unknown totally positive weight

    h in K_s^+,
    Var(h)<=(1-delta) g^2,
    av(h)<=C min(h),
    g=GM(h).                                            (1)

The second condition bounds the mean relative to the least weight, not the greatest weight relative to the least. It permits a condition number growing with n. Unknown positive rational scaling is already included in (1), and arbitrary scalar charts and integral basis changes are permitted.

Take the inherited good event

    {y in A^-1:q_0(y)<=C^2}={y in R:q_0(y)<=C^2}.        (2)

For every fixed C this event has probability 1-exp(-n^Omega(1)) over the independent orientation bits, by the fixed-cap proof immediately below. It is uniform over all weights satisfying (1), since (2) concerns the unweighted ideal alone. The online procedure is not assumed to decide whether (2) holds. The family probability proof, rather than an untested inference from a returned candidate, establishes this promise.

The same ideal and algorithmic arguments apply to any cohort setup with the stated edge bounds once (2) is established. The probability assertion uses the full preceding restrictions, including a(2b+theta)<1 and the suffix overshoot bound; the edge bound c_l<sqrt(2) alone does not imply it. The standard explicit setup suffices for the asserted family. No prime distribution assumption beyond the predecessor is added here.

### A complete fixed-cap extension of the public cohort argument

Put E=C^2. Let L_p be a fixed constant such that every cohort prime p is at most n^{L_p}; use natural logarithms in this proof. The two inputs from the public proofs are the sharp denominator inequality and the stable-lattice Gaussian bound. The first says that a nonintegral z in degree d with q_0(z)<=E has log N den(z)>=d log(2)/(4E), with no upper bound on the denominator norm. The second says that a stable determinant-one lattice of rank d has Gaussian mass at exponent -pi[10(log_2 d+2)]^2||z||^2 at most 3/2. They are respectively stated and proved in [SHARP_DENOMINATOR_ENERGY_GAP.md](../../SHARP_DENOMINATOR_ENERGY_GAP.md) and cited in [HIDDEN_TOWER_ORIENTATION_SVP.md](../../HIDDEN_TOWER_ORIENTATION_SVP.md) from the reverse Minkowski theorem. Here E>=1, so the denominator inequality's assumption E>=1/4 holds.

Fix an orientation draw with a fractional y in A^-1 of q_0(y)<=E. Let l be the earliest cohort used by its denominator. All remaining allowed denominator ideals extend from K_l. Expand y in the integral orthogonal relative power basis over K_l and choose a coefficient z with a pole at some cohort-l prime. Then q_l(z)<=E, and each rational prime at which z has a pole fixes one orientation bit. Write t for the number of these bits. This choice of a witness is made only in the probability proof; it is not an algorithmic search.

For l<m<=s put e=2^{m-l} and write z=sum_{i<e} zeta_(2d_l)^i z_i over K_m. At the contraction of the designated cohort-l prime, pz has one nonzero evaluation and e-1 zero evaluations at the relative roots. Its inverse finite Fourier column has all e entries nonzero, since p is odd and completely split and e is a power of two. Thus every z_i is nonzero and has a pole there. Orthogonality gives some z_i with q_m(z_i)<=E/e. If J is its denominator ideal, the nonzero integral ideal (z_i)J and AM-GM imply

    log NJ >= (d_m/2) log(e/E).

Relative coefficient projection introduces no new primes or higher exponents: the relative power basis is integral, including after localization. A used prime from a cohort j<=m contracts to one prime of K_m and contributes at most L_p log n to log NJ. For j>m, even admitting every selected site contributes at most d_m log c_j. Therefore

    ((m-l)/2)log 2 - (1/2)log E
        <= (L_p t log n)/d_m + sum_(m<j<s) log c_j.     (P1)

Write u=s-l. Choose an integer q_E, depending only on E and b, with (1/2+b)q_E log 2>(1/2)log E+2, and set m=l+ceil(theta u)+q_E. If u exceeds a fixed E-dependent constant then m<=s. The final sum in (P1) is at most b(s-m)log 2+o(1), including when m=s, while theta=b/(1/2+b). Hence the left side of (P1) minus that sum is bounded below by a positive constant. Since d_m is at least a fixed E-dependent multiple of d_l/2^{theta u}, this yields t>=c_E d_l/(2^{theta u}log n) for some c_E>0. If u is bounded instead, the denominator inequality gives log N den(z)>=d_l log 2/(4E). Each used bit contributes at most 2^u L_p log n to this norm, because its selected lower prime extends to at most 2^u sites. Shrinking c_E if necessary proves in both cases

    t >= c_E d_l/(2^{theta(s-l)}log n).                 (P2)

Independently at each cohort j, choose uniformly ceil(|Q_j|/log n) bits to leave unrevealed and expose all others. For a fixed full draw and its chosen bad witness z, the number U of required bits left unrevealed has expectation at least t/log n and variance at most its expectation: sampling without replacement gives negative correlation within a cohort, and cohorts are independent. The lower bound (P2) tends to infinity uniformly after division by log n, since d_s grows polynomially. Chebyshev's inequality therefore gives, for sufficiently large n, probability at least 1/2 that

    U >= c'_E d_l/(2^{theta(s-l)}log^2 n).

This conditioning is on the full draw before selecting the unrevealed locations, so it assumes no independence between the witness and its original orientations.

Now condition on the exposed locations and their values. Every possible z at level l belongs to a fixed fractional coefficient ideal: admit the known orientation at every exposed prime of cohorts j>=l, both orientations at every unrevealed prime, extend to K_l and invert. Its reciprocal length determinant root is O(c^{s-l}). Indeed the extra log norm root caused by the unrevealed choices is at most sum_{j>=l}(L_p log n)ceil(|Q_j|/log n)/d_j=O(1), using |Q_j|=Theta(d_j/log n) and the suffix overshoot bound. A coefficient ideal, rescaled to determinant one, is stable: the scalar root acts irreducibly and isometrically, so its canonical first subspace must be the full space. The quoted Gaussian bound therefore gives at most

    exp(O_E(c^{2(s-l)}log^2 n))

candidate vectors through q_l(z)<=E. Explicitly, after determinant normalization each has squared length O(E c^{2(s-l)}); its term in the bounded Gaussian sum is at least exp(-O(E c^{2(s-l)}log^2 n)). This accounts for the enlarged cap directly.

A candidate requiring both orientations of a rational prime is impossible. Every other candidate requiring U specified unrevealed bits is admitted with probability exactly 2^{-U}. A conditional union bound, the preceding probability 1/2, and a sum over the earliest levels give

    Pr[there is a fractional word through E]
      <= 2 sum_(l<s) exp[O_E(c^{2(s-l)}log^2 n)
               - Omega_E(d_l/(2^{theta(s-l)}log^2 n))]. (P3)

The ratio of the positive to negative powers before logarithmic factors is 2^{(2b+theta)(s-l)+l}/n. Its logarithm is affine in l, and the endpoint ratios tend to zero by fixed polynomial margins from a(2b+theta)<1 and a<1. Thus the negative term dominates uniformly; it is at least a constant times d_s/log^2 n. Equation (P3) is exp(-Omega_E(n^{1-a}/log^2 n)), which implies (2). Since R is contained in A^-1, excluding fractional points proves equality of the two balls. The extension idea is recorded in the frozen NONRADIAL_FIRST_SHELL_CIRCLES_ON_RAMIFIED_OVERIDEALS.md; the complete argument needed here is the one just given from the public cohort, denominator and reverse-Minkowski inputs.

## 2. The original input determines the true profile ideal

From the marked Gram recover an arbitrary scalar chart (I,alpha). Its value ideal

    V=alpha I bar(I)=h (A bar(A))^-1                     (3)

is independent of the scalar gauge. Let H_s=Gal(K_0/K_s). Form, using actual ideal intersections,

    J_s=intersection_(t in H_s) tV.                      (4)

Since h is fixed by H_s, its principal ideal is H_s-stable. Therefore

    J_s=(h) [sum_(t in H_s) t(A bar(A))]^-1.             (5)

The sum ideal in (5) is R for every orientation. To see this, consider a rational prime born at level l<s. Each of its selected K_l primes extends to exactly 2^l sites in K_0. An H_s-orbit is the set of primes above one K_s prime and has 2^s sites, because the rational prime is completely split. The selected prime and its conjugate contract to distinct K_s primes; complete splitting and d_s>2 exclude a conjugation-fixed prime there. Thus each of the two relevant H_s-orbits has only 2^l<2^s sites in A bar(A). Every orbit has an absent site, and the minimum valuation among its H_s-translates is zero. This proves

    J_s=(h).                                            (6)

No orientation, prime factorization or envelope is used to compute (4). The proof uses their hidden description only to establish (6). If s is not specified by the public family parameters, try all standard lower fields K_t, 0<=t<=log_2(n)-1. There are O(log n) such trials; the true t=s is included. Each actual intersection has polynomial size and original bit cost. All wrong subgroup trials receive the same fixed budgets below.

More generally the identity only requires stability of (h), rather than of h itself, and absence of a full H-orbit in A bar(A). The explicit family here uses h in K_s^+ so that those hypotheses are proved directly.

## 3. A constant bank of scalar centers recovers a profile

At a candidate ideal J compute its coefficient-metric length determinant root

    g_J=(NJ)^(1/n).

This is a length scale for the profile lattice; its squared scale is g_J^2. For the true J=(h), g_J=g. The arbitrary-center unary list at fixed length radius g_J/gamma is available for any fixed gamma>1: coefficient ideals are semistable under the irreducible scalar mark. We use only this primary radius, not a larger unproved ball.

Choose an integer Q>=8/delta and a positive rational g' with

    g_J<=g'<=(1+delta/100)g_J.

Try the scalar centers jg'/Q for 0<=j<=ceil(CQ). On the true branch, g<=av(h)<=Cg, so one center differs from av(h) by at most g'/Q<delta g/7. At that center the squared distance of h is

    q_0(h-center)=Var(h)+(av(h)-center)^2
                <=(1-delta+delta^2/49)g^2
                <(1-delta/4)g^2
                <=g^2/(1+delta/8)^2.                    (7)

Thus gamma=1+delta/8 is a fixed valid list parameter. The final inequality follows from (1+t)^-2>=1-2t for t>=0. All centers have polynomial bit height, and their number depends only on C and delta. There is no numerical scan over the size of g.

The actual list call has rational input: by certified root approximation choose a rational squared radius R_J^2 strictly between (1-delta/4)g_J^2 and g_J^2/(1+delta/8)^2. This open interval has fixed relative slack, since delta is fixed and the preceding elementary inequality is strict for t>0. Polynomial-bit lower and upper rational approximations to g_J therefore suffice. Equation (7) places the true h strictly inside this rational radius, which remains below the primary list threshold. No algebraic-valued radius is passed to the list routine.

For every listed h' check exactly that it is real, totally positive, generates J, and satisfies

    av(h')<=C min(h').                                  (8)

The last test is the family of exact real-algebraic inequalities h'_nu>=av(h')/C. The true h passes. No variance test on a false h' is needed after the list. All candidate heights are polynomial in the written source and the fixed constants.

There is also an implementation using only the canonical-filtration quantum primitive. Put F=K_0^+, m_F=[F:Q], and compute the actual contracted ideal a=J intersection F. Its coefficient length scale is kappa=(N_F a)^(1/m_F). On the true branch J=(h), a=h O_F and kappa=g_J; no such equality is assumed on a false branch. Choose a rational squared scale kappa_-^2 with (1-delta/8)kappa^2<=kappa_-^2<kappa^2, and replace the requested squared radius by min(R_J^2,kappa_-^2). On the true branch both arguments of this minimum exceed (1-delta/4)g_J^2, so (7) still retains h. On every branch the radius is strictly below the actual contracted-ideal scale. Apply [SHIFTED_REAL_IDEAL_DECODING.md](../dyadic-single-row/SHIFTED_REAL_IDEAL_DECODING.md) at this rational radius and the same rational scalar center. Its Hermite-polynomial construction uses a fixed degree: the predecessor's finite choice of decoder radius parameter 5/4, r=999/1000 and k=256 is sufficient, giving native K-rank 257. Only the smaller radius kappa is needed here. Factoring the returned degree-at-most-256 polynomial and filtering its field roots are classical and polynomial in the original bits. Computing a, its norm, the rational scale bounds and the adjusted radius also has polynomial bit cost. This replaces every affine profile-list call by a fixed-rank canonical-filtration call; together with the norm-completion implementation below, all quantum calls use that one primitive. This is not an assertion that only one call is made.

## 4. Membership forces the same cofactor on every solvable true-ideal trial

For a candidate surviving (8), prescribe

    x bar(x)=h'/alpha, x in I.                           (9)

Suppose the subgroup trial is the true one, so (h')=(h) and GM(h')=g. In hidden coordinates, any solution y in A^-1 satisfies y bar(y)=h'/h. From (1), (8) and geometric mean bounds,

    min(h)>=g/C,        av(h')<=Cg,
    q_0(y)=av(h'/h)<=C^2.                               (10)

By (2), y is integral. Taking norms gives |Norm(y)|=1, since (h')=(h). Hence y is an R-unit and its actual word cofactor is exactly

    (y)(A^-1)^-1=A.                                    (11)

This is stronger than knowing only the cofactor product A bar(A): integrality from the fixed clean cap removes all other orientation allocations on every solvable filtered true-ideal trial. No unit or solution is assumed supplied.

Now run the prescribed-norm algorithm with the fixed bound c_*<sqrt(2) at every tower edge. The theorem [ASYMMETRIC_COFACTOR_PHASE_COMPLETION.md](../../ASYMMETRIC_COFACTOR_PHASE_COMPLETION.md) applies to (9) directly, without prime support or valuations. At levels l<s, later cohorts extend across the current edge, the cohort born at l contributes exactly c_l, and earlier cohorts have already disappeared by taking the largest extended factor. After level s the cofactor is trivial. Thus (11) satisfies the same charged budget on every solvable filtered true-ideal trial. The true h has the hidden solution y=1, so at least one trial succeeds.

The prescribed-norm routine has a polynomial branching tree of fixed-native-rank filtration calls and a fixed original-height exponent. Use its bounded amplified implementation on every candidate, including false candidates and wrong subgroup trials. A wrong trial may fail or return a verified original word; neither outcome is taken as a completeness certificate. At a Gaussian terminal, compute a generator g_0 of its fractional ideal by Gaussian Euclidean arithmetic and reject unless the exact ratio h_E/(g_0 bar(g_0)) is one. If it is one, return the four unit multiples of g_0 and verify their lifts. This rejection retains every protected true-ideal solution: by (11) its cofactor becomes trivial by level s and stays trivial, so its Gaussian leaf is generated by that solution. No Gaussian integer factorization or potentially large terminal representation list is needed. The predecessor's original-coordinate saturation, covolume rejection and basis refresh bound the heights on failed branches as well. The quantum work is confined to the canonical-filtration and arbitrary-center list calls; ideal arithmetic, polynomial factoring over number fields, terminal arithmetic and original word verification are classical.

## 5. Original firsts from any successful true-ideal profile

For the true h, every original first is no longer than the hidden word 1, whose physical energy is av(h). Its unweighted coefficient norm is therefore at most av(h)/min(h)<=C. Equation (2) makes every such first integral.

A solution y of any filtered true-ideal trial is a unit by (10). Its rotations generate the same hidden integer ring yR=R. In that frame the physical weight is h'. The first is an integer coefficient vector in this frame and is no longer than y, so (8) bounds its squared coefficient norm by C. Enumerating all integer coefficient vectors of squared norm at most C in the returned frame, evaluating their original Gram and checking membership, therefore finds every original first. The number of vectors is n^O(ceil(C)).

Do this for all returned frames, compare the original nonzero energies and deduplicate ties. A true subgroup/profile trial is guaranteed on the good event and its successful list/norm calls. Other frames add only actual checked words and cannot lower the answer below the original minimum. All subgroup, center, false-candidate and terminal costs are included in

    2^O_(C,delta,c_*)(log^2 n) poly(original bits).        (12)

Correctness is a bounded-error assertion on the established good family, not a promise-free recognition of that good event. The online algorithm uses only the original marked input and fixed family constants, and does not require h, its scale, A, D, a phase, a prime list, or a pointed first.

The physical squared scale is g/M^2. Every first has physical energy at least min(h), so

    mu/g_physical>=M^2/C.                               (13)

The inherited choices with M^2>=n^gamma, for any fixed gamma<2/3, retain polynomially growing normalized minima.

## 6. Explicit weights of growing condition number

Let m=[K_s^+:Q]=d_s/2, which is Theta(n^(1-a)) and grows polynomially in n. In the m real embeddings, set a target array equal to 1+sqrt(m)/4 at one position and equal to 1 elsewhere. Its mean is 1+1/(4sqrt(m)), and its variance is

    (1-1/m)/16.

Construct an element h in K_s^+ whose embeddings approximate this array within 1/(100m). This is deterministic polynomial-bit real-field interpolation: use the real power-basis coordinates 1, eta^j+eta^-j, interpolate the array with certified cosine intervals, and round rational coefficients on a mesh smaller than 1/(200m^2). All basis embedding magnitudes are at most two. A modest further refinement handles the interval errors. The resulting coefficient heights are O(log m), and no common field of embeddingwise radicals is adjoined. If desired, zero rounded coefficients may be perturbed by a still smaller mesh so the weight is dense in the growing lower field, keeping the same margin.

The resulting h is positive, with min(h)>=0.99. Its mean is at most 1.26. Centering is an orthogonal contraction in the normalized embedding norm, so its standard deviation is at most 1/4+0.01=0.26. Therefore

    Var(h)/GM(h)^2 < (0.26/0.99)^2 < 1/4,
    av(h)/min(h)<2.                                    (14)

Yet max(h)/min(h)=Omega(sqrt(m))=Omega(n^((1-a)/2)). These weights escape every fixed condition-number bound. They satisfy the preceding theorem with, for example, C=2 and delta=1/2; the weaker variance margin is chosen to preserve slack. They need not be supplied to the online algorithm. Arbitrary rational positive scaling and hidden integral coordinates remain allowed.

For this explicit spike family the profile stage has a smaller constant-rank implementation. From (14), Var(h)/g^2<(26/99)^2<7/100. At each candidate J choose a rational g_- with g_J/2<g_-<=g_J and use centers jg_-/256, 0<=j<=1024. On the true branch they cover the mean interval [g,2g] with error at most g/256, so the squared profile distance is less than (7/100+1/256^2)g^2<(29/100)^2g^2. Choose a rational squared radius between (29/100)^2g_J^2 and (3/10)^2g_J^2. On false ideal trials apply the same actual-contraction adjustment as in Section 3, now capping the squared radius below (3/10)^2kappa^2 using a rational lower approximation whose relative squared factor exceeds (29/30)^2. This preserves the true strict margin and prices every false call.

At this smaller radius there is a direct rank-two proof, without Hermite polynomials. For the rational squared radius R_0^2 and scalar center t use the actual coefficient module M=R plus (a R)^-1 T and the local squared norm

    H(f_0,f_1)=|f_0+t f_1|^2+R_0^2 |f_1|^2.

Its local Gram determinant is R_0^2, and N_K(aR)=(N_F a)^2, so its squared normalized determinant is R_0/kappa. For each x in a in the requested ball, evaluation has local squared dual norm 1+|x-t|^2/R_0^2. Arithmetic-geometric mean and the physical mean-square bound give

    nd(M)^2=R_0/kappa,
    GM_sigma ||ev_x||_sigma^2<=2,
    nd(M)^2 GM_sigma ||ev_x||_sigma^2<3/5<1.            (15)

Evaluation takes M into R. Equip that target with the local inverse-evaluation weights; it is a semistable unary coefficient lattice. Semistability of the first nonzero canonical term, quotient contraction, and (15) force its whole evaluation image to vanish. Any nonzero row of the term is a nonzero polynomial of degree at most one. A constant row rejects the trial; otherwise its root is obtained by field division and checked for realness, membership, radius and (8). Thus every occupied ball returns its unique point, while every empty call still has the same bounded cost. Uniqueness also follows directly: a nonzero difference in a has coefficient length at least kappa, whereas two points in the ball would be at distance at most 2R_0<kappa. The profile stage therefore uses only native-rank-two canonical-filtration calls and classical field arithmetic. The prescribed-norm descent still has its separate fixed rank depending on c_*; no rank-two bound for that entire descent is asserted. No numerical certificate is needed for (15).

On the good event, an original first is integral and has coefficient norm at most two. Every nonroot integer word has coefficient norm at least two and hence physical cost at least 2min(h)>av(h). Thus the complete first shell consists precisely of the signed coefficient roots. Its normalized minimum is M^2 av(h)/GM(h)>=M^2. The ordinary indecomposability argument from the hidden-cohort predecessor still applies: any orthogonal decomposition assigns each first root to one summand; their spanning property makes the resulting projection a coordinate projection. This diagonal coordinate projection is also self-adjoint for q_0, so preservation of A^-1 implies preservation of its coefficient dual. The top cohort's full-support split-prime check then excludes every proper such projection. No first word, frame or orientation is given to the solver.

## 7. Relation to circle and tensor readout

This corollary supplies an actual original-word acquisition through the profile ideal and arithmetic membership. It does not need a four-tag prefix after the frame is recovered. In particular it should not be presented as a new guarantee that the general four-tag metric has rank two. A known profile by itself supplies only the radial equation |sigma x/x|^2=sigma(h/alpha)/(h/alpha); for an involution its automatic reciprocal repeats that equation. The finite Hermitian-circle reader still requires its independent nonradial condition in a general input.

The additional positive scope here is instead concrete: unreported prime envelopes, a growing lower field, and unbounded metric distortion, with a fully charged original first-shell recovery. None of the ideal or profile gates is asserted on every canonical unitary class.

## Sources

- DENSE_WEIGHTS_ON_HIDDEN_OVERIDEALS_FROM_THE_PROFILE_IDEAL.md, SHA 86f423d1a42b22186525e9df18e564f02de50ad6aeed25c0c232ab76af36e121: provenance for the source-computed intersection and scalar profile list, fully proved here; full frozen source read.
- [HIDDEN_TOWER_ORIENTATION_SVP.md](../../HIDDEN_TOWER_ORIENTATION_SVP.md), SHA 87e692555537354fb390e67f19ede1b61795e68612470a9802f3744c55b59f0a: cohort model, probability and original-input asymmetric norm completion, full operative proof read.
- [SHARP_DENOMINATOR_ENERGY_GAP.md](../../SHARP_DENOMINATOR_ENERGY_GAP.md), SHA 8558239cc0582f96d6b64a6f2410ef195fc4abf7041026e2a72dad9dbb367429: public denominator inequality for every fixed numerical cap and unrestricted denominator norm; full proof read.
- NONRADIAL_FIRST_SHELL_CIRCLES_ON_RAMIFIED_OVERIDEALS.md, SHA 27f65b2ddbc4350562433eddfdaee883ee146741289aa8d0af1b9d5abf38427e: provenance for the fixed-C clean-ball extension; its needed proof is included in Section 1, so this frozen note is not a proof dependency.
- [ASYMMETRIC_COFACTOR_PHASE_COMPLETION.md](../../ASYMMETRIC_COFACTOR_PHASE_COMPLETION.md), SHA 0b561173e9cb5fe0ef07b897138aeedd571ff8c8405bbc482615ba04c7dc17fe: exact prescribed-norm contract, original-coordinate height reset, false branches and Gaussian terminals, full proof read.
- [SHIFTED_REAL_IDEAL_DECODING.md](../dyadic-single-row/SHIFTED_REAL_IDEAL_DECODING.md), SHA 1eaa47f1b04b75994b45c0ad1871480cd4dda1778bf1c74cbaf576501482720e: optional filtration-only shifted real-ideal list, including the fixed-degree finite certificate and arbitrary rational centers; full source read, no numerical certificate rerun.
- [Primary unary arbitrary-center list and fixed-rank filtration contracts](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/papers/01-quasi-polynomial-quantum-algorithms.pdf) at formal-math commit 487d55985d80f85f6b749248c513ec43eae38336. The full filtration development is in [Working Chapter 31](../../manuscript/advent-2026-working/EXACT_CANONICAL_FILTRATIONS_BY_ELEMENTARY_MODIFICATIONS.md) and its preceding chapters.
