# Affine unit-carry fibers of joint Fourier sections

Alexander Kolpakov — Advent 2026

Analytical proof note, 11 December 2026.

This note gives a complete original-word reader from an actual integral joint section and a unit-valued carry. One affine fiber suffices for every possible signed-root carry. It also records two source-computable diagnostics that a proposed first-crossing argument must respect. No probability of simultaneous unit carry and useful section capture is inferred.

## 1. Actual section and the adjacent carry

Let K be a dyadic cyclotomic field of degree n, R its ring of integers, and q0 the normalized-trace coefficient norm. Let V contain R be an actual fractional ideal. The unchanged original objective and its K-linear transport are kept on V throughout.

For a written row a=(a0,...,am) in K^(m+1), put

    Gamma={(u,v):u in V, v-a u in R^(m+1)}.

Give Gamma any written positive rational invariant Hermitian metric H. Let W be an acquired K-subspace, and compute the saturated actual section S=Gamma intersect W. The application is a complete canonical prefix through a squared threshold E, but the fiber construction itself only needs S and H.

A fixed original shortest word x is captured if its actual sampled tag p=(x,y) lies in S and q_H(p)<=E. Capture is not an observable flag.

If the source projection of W is zero, record a structural miss. Such a section cannot contain a nonzero original first. Henceforth that projection is K.

For two consecutive one-tap frequencies, write a1-a0=1 and use

    ell(u,v)=v1-v0-u.

Then ell(Gamma) is contained in R, since vj-aj u is integral. For actual centered outputs yj=center(aj x), the carry

    w=y1-y0-x

is an actual integral word. The conclusions below also apply to any written K-linear ell with ell(Gamma) contained in R.

## 2. One exact unit fiber, with no root guess

Compute the ideal J=ell(S), using an ordinary integer basis of S. A root carry is possible in S only if J=R: an integral ideal contains a unit precisely when it is R. If J is proper, record failure of this particular unit-fiber reader. This does not assert failure of the original section.

When J=R, integer normal forms find p1 in S with ell(p1)=1. Compute

    S0=S intersect ker(ell),       S1=p1+S0.

These are the actual homogeneous kernel and affine integral fiber. For every signed cyclotomic root eta, multiplication by eta gives

    {p in S:ell(p)=eta}=eta S1.

All such roots are isometries of H and of the original objective. Thus if a captured first has root carry eta, then eta^(-1)p belongs to S1, has the same cap, and its original coordinate is an original first in the same root orbit.

This argument uses actual module membership and root isometries. It does not require the centered-representative map to commute with signs at a half-integer tie.

It is enough to process S1 once. Rotating its returned original words produces the corresponding root orbits. There is no unknown-root trial or root-selection probability.

## 3. Direct-coordinate and affine-ideal alternatives

Let pi denote the first-coordinate projection. Compute the ideal

    C0=pi(S0)

and u1=pi(p1). If C0=0, every point of S1 has the single original coordinate u1. Verify and return that coordinate and its root orbit. On a captured unit-carry branch this is an original first. No lattice-ball call is required.

The geometric criterion for this direct case is explicit. Put E0=W intersect ker(pi). If ell vanishes on E0 and is nonzero on W, then ell factors through the one-dimensional source projection, so ell=kappa pi for a computable nonzero kappa in K. The unit fiber has u=1/kappa. If ell vanishes on all of W, the fiber is empty. If ell is nonzero on E0, the kernel of ell still projects onto K, and C0 has full unary rank; the following affine case applies.

Assume C0 is nonzero. Then pi(S1)=u1+C0 exactly, not merely a set of necessary congruences. This follows directly by projecting the actual affine integer basis. Every compatible source coordinate has an integral lift in S1, although its shortest real lift need not be integral.

Let Z0=S0 intersect ker(pi). Project orthogonally in the metric H away from the real span of Z0. The projected homogeneous space of S0 has K-rank one. Choose any h in the K-span of S0 with pi(h)=1, project h orthogonally away from Z0, and call the result h0. Project p1 similarly and put b=p1_projected-u1 h0. Then the least real lift of a source coordinate u in the affine span of S1 is

    h0 u+b.

All projectors and vectors are written over K, obtained by rational Hermitian linear algebra. Completing the square gives

    q_H(h0 u+b)=av(tau (u-z) bar(u-z))+E_min,

where tau in K+ is totally positive, z in K, and E_min is nonnegative and rational. These quantities are computable exactly: tau=h0* H h0, the cross coefficient determines z, and E_min=q_H(b)-av(tau z bar(z)). Positivity of H proves the nonnegativity. No square root or independent conjugate field extension is used.

Consequently a captured unit-carry first, after its harmless root rotation, lies in

    u1+C0,        q_tau(u-z)<=R2,        R2=E-E_min.

This is a necessary real least-lift inequality together with an exact integral source coset. It suffices for a complete reader: extra words caused by dropping the integral vertical minimization are verified in the original source and compared in its unchanged objective.

## 4. Paid affine readout and every false branch

Use the established complete unary affine-ball algorithm at squared radius 2 g_tau(C0), where

    g_tau(C0)=(N C0)^(2/n) GM(tau).

Translate the lattice by u1, so its rational target is z-u1. The measurable sufficient gate is

    0<R2 <= 2 g_tau(C0).

For written rational data, this is exactly checked by

    R2^n <= 2^n (N C0)^2 N(tau).

If R2<0 there is no cap point in the real fiber. If R2=0, the only possible original coordinate is z; test z in u1+C0 exactly. These cases require no division by a zero radius. If the positive-radius gate fails, this reader reports a measured failure without rejecting the original lattice instance.

When the gate passes, list the complete affine ball, translate back, transport to the original lattice, discard zero and perform exact membership and original-norm comparisons. The direct-coordinate and zero-radius alternatives use the same checks and also discard zero. Allocate the imported reader's completeness error explicitly. On a captured unit-carry branch the list contains an original first. On all other branches the output can be empty or consist only of longer genuine words; none is certified minimum merely because it was returned.

The imported theorem is the complete arbitrary-rational-target unary 2g theorem in [Affine and projective balls from skipped Frobenius steps](../dyadic-single-row/AFFINE_AND_PROJECTIVE_BALLS_FROM_SKIPPED_FROBENIUS_STEPS.md). Its interpolation and original-word completion are operative imports, not reproved here. The present note supplies the exact affine input, target, metric and gate.

At fixed output rank, all field projectors, kernels, ideals, image tests and normal forms have polynomial cost in the actual acquired encodings. The affine reader costs 2^O(log^2(2n)) times a polynomial in those encodings, with its fixed original-height exponent. All supplied phase, metric and accuracy bits are included. Empty image ideals, failed gates and empty lists are charged.

For a bounded portfolio of J acquired sections, allocate the total completeness error among all J calls, and pay all J formation/readout costs. A numerical lower bound p for the simultaneous event “captured original first, root carry, and passing affine gate” is sufficient for bounded repetition with O(p^(-1) log(1/delta)) independent trials of the same written experiment; a uniform conditional lower bound also suffices for adaptive trials. The numerical factor p^(-1) is charged. Merely lower-bounding the root-carry event or the structural gate separately is insufficient. No such universal simultaneous bound is established here.

## 4a. A recognizable direct-word terminal and its exact comparison

There is a structural event for which no separate unit-carry probability is required. Retain the actual section S, its source projection C=pi(S), and the vertical K-space E0=W intersect ker(pi). Test the following written conditions:

    ell(E0)=0,    ell(W) is nonzero,    J=ell(S)=R.

Then ell=kappa pi on W for a computed nonzero kappa in K, and J=kappa C. In particular 1/kappa is a genuine member of C, before any probabilistic claim.

Choose an actual ordinary integer basis of S, let G be its rational positive Gram for H, and let T be the rational matrix giving ell in the ordinary power basis of R. Thus q0(ell p)=z^t T^t T z and q_H(p)=z^t G z for ordinary coordinates z. Test the exact rational positive-definiteness condition

    2G-E T^t T is positive definite.

Rational symmetric elimination decides this condition in polynomial bit complexity. Equivalently there is a strict operator bound L with q0(ell p)<=L q_H(p) and LE<2. One may instead provide a rational L and certify L G-T^t T positive semidefinite together with LE<2. No uncharged spectral approximation or margin search is needed for the direct positive-definiteness test.

On this recognizable event G_dir, every captured nonzero original first x satisfies

    0<q0(kappa x)<2,     kappa x in R.

The ordinary coefficient cube has integer squared norms, and its norm-one words are exactly the signed roots. Therefore kappa x is a root, and the single field division 1/kappa is an original first up to such a rotation. This is an entirely classical readout after the acquired section. Return its full root orbit, with the usual exact original membership and objective checks. No claim about minimum status is made on an unrecognized noncapturing branch.

In fact, on the captured event, the principal original subideal is acquired exactly. Integrality gives kappa C contained in R, while kappa x is a unit and x belongs to C. Thus R is contained in kappa C and

    C=kappa^(-1)R=(x).

If the fixed-first omission probability of the actual section experiment is at most beta_total, including charged preprocessing and finite-implementation errors, then

    Pr(G_dir and original-word recovery)>=Pr(G_dir)-beta_total.

The direct test is computable for every trial, including all false trials. Consequently the existing calibrated-filter procedure can measure its rate and condition on it with the same numerical rate, confidence and bounded-portfolio costs. This removes a separate root-event factor; it does not establish a lower bound for Pr(G_dir).

This terminal has a useful but limited relation to the earlier complete origin reader. Let tau be the least-lift unary metric on C obtained by quotienting W by E0. Because ell=kappa pi, its squared operator norm is max_sigma |kappa_sigma|^2/tau_sigma. Any valid L is at least the geometric mean of these local ratios. With J=kappa C, the ideal and metric identities give

    L >= GM(|kappa|^2/tau)
      = (N J)^(2/n)/g_tau(C)
      >= 1/g_tau(C).

The last inequality already holds for any nonzero integral J, even before imposing J=R. Hence LE<2 implies E<2g_tau(C), which is inside the established origin radius (14/5)g_tau(C). The direct terminal saves the complete-list call and identifies a principal first-generated ideal; it does not enlarge that origin reader's passing region. Searching small proportional dual rows cannot evade this comparison. A genuinely stronger event must use additional affine or nonlinear structure, or establish new input-dependent capture probabilities.

## 5. A measured neutral-line test

For the adjacent construction, the raw line

    N={(u,a u):u in K}

satisfies ell(N)=0, and its actual lattice in Gamma is the entire copy {(u,a u):u in V}. Compute its squared normalized determinant g_H(N_V).

If W is the complete canonical prefix through E and g_H(N_V)<=E, then N is contained in W. Indeed a nonzero image of this unary line in the remaining quotient would have no larger squared normalized determinant by orthogonal contraction, contradicting the quotient's least canonical slope being greater than E. This is the same complete-prefix retention principle as in the joint quotient proof.

It follows that S0 contains N_V and therefore C0=V. Fixing a unit adjacent carry cannot then give the direct-coordinate case or a proper original ideal. An affine metric/center readout may still pass, but it must be checked by Section 4; generic transversality cannot be assumed.

For the diagonal metric q0(u)+sum_j rho_j q0(vj), the test is explicitly

    g_H(N_V)=g_q0(V) GM(1+sum_j rho_j aj bar(aj)).

For scalar one-tap frequencies this uses ordinary rational absolute squares. It is a source-computable diagnostic, not an inference about an unknown first.

The full-copy statement above is specific to the raw graph v=a u: its difference from the defining graph is zero. For another proposed graph v=T u, its actual source ideal is C_T={u in V:(T-a)u in R^(m+1)}. One may use the full V formula only after checking (T-a)V is contained in R^(m+1). Otherwise compute the saturated actual graph on C_T and its actual metric determinant. An algebraic neutral graph alone does not provide the full lattice copy.

There is also a binary comparison. Suppose the actual binary module is V direct sum R, whose second coordinate is the unit carry itself, so a coupled metric has the completed-square form

    q_H(u,w)=q_A(u-z w)+av(t w bar(w)),       A,t>0.

The raw line w=0 has scale g_A(V). If the complete canonical prefix through E excludes it while containing the captured point (x,1) below E, then

    q_A(x-z)+av(t)<=E<g_A(V).

The already available affine 2g reader therefore recovers x from the same written center and metric. Such a binary coupled-metric argument is a way to acquire an affine certificate; it is not a stronger readout after that certificate is known. With further output directions the exact affine quotient of Section 3 retains their costs.

## 6. Why the old small-noise gate does not price a unit crossing

For two adjacent actual tags, if q0(x)<=U and q0(y0),q0(y1)<=B, then

    sqrt(q0(w)) <= 2 sqrt(B)+sqrt(U).

If the right side is strictly below one, integrality forces w=0. Under a combined bound q0(y0)+q0(y1)<=B_tot, the sharper sufficient condition is sqrt(2 B_tot)+sqrt(U)<1. These conditions are exact consequences of the integral coefficient cube; they do not use a probabilistic independence assumption.

Thus in that small-noise regime a genuine unit crossing cannot be charged using the old cap-retention event. Conditioning the exact one-tap sine law on a high-frequency annulus changes the retention question. The annulus mass can be priced, but it does not supply the missing joint probability of a unit carry, an acquired section containing its actual pair, and the measured affine gate.

The next constructive requirement is consequently precise: acquire a coupled/affine section that retains a unit crossing while excluding the raw neutral line, or establish the affine radius gate even when that line remains. The new fiber algorithm performs the resulting original-word readout without an unpriced root guess or integer-wrap relaxation.

This note develops the actual [vertical-quotient construction](JOINT_FOURIER_SECTIONS_VERTICAL_QUOTIENTS_AND_MEASURED_READOUT.md), including the raw-neutral-line diagnostic and the direct-coordinate case. The calibrated event interface is developed in [Chapter 40](../../manuscript/advent-2026-working/CALIBRATED_FOURIER_SECTIONS_AND_ORIGINAL_RETENTION.md), and the joint Fourier formation theorem is [Chapter 42](../../manuscript/advent-2026-working/COMPACT_CANONICAL_FRAMES_AND_JOINT_FOURIER_EQUATIONS.md).
