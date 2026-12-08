# An exact extension-site minimum descends from the projected image

Yes: a minimum over the pair's quadratic extension recovers an
original minimum when the lattice on the extension site is the
ACTUAL PROJECTED IMAGE of the original lattice. Trace is an exact
inverse on that image, and the extended normalized-trace energy is
exactly half the original energy. No assumption that an original
minimum lies on an individual spectral line is needed.

This is the literal extension-site version of the existing
[whole-lattice CM-order transfer](QUADRATIC_SITE_MINIMUM_TRANSFER.md).
It is not a new exact unary SVP solver. The projected image retains
all original conductor and membership conditions, and has the same
ordinary dimension as the source. The distinction from the
intersection of a site with a scalar-extended integral lattice is
essential; an exact example below separates those two lattices.

Author, root, proof auditor and results auditor completed full
saved-text reviews with PASS, including the explicit image-basis
Gram and the remaining value/ideal problem (9a). No mathematical program,
experiment, source call or historical replay was executed.

## 1. The acquired orthogonal pair and the extended metric

Let K=Q(zeta_(2n)), R=O_K, and let L be a full projective R-lattice
of rank two in V, equipped with a positive Hermitian form H and
original metric

    q_K(x)=av_K H(x,x).

In the current canonical applications L is integral and unimodular.
The [determinant-twisted real structure](DETERMINANT_TWISTED_CANONICAL_REAL_STRUCTURE.md)
acquires an orthogonal two-site algebra for the completed square
or quartic branches, including nonfree inputs. Suppose that this
algebra is a NONSPLIT quadratic field

    E subset End_K(V).

It is stable under the H-adjoint. Its positive involution dagger
extends conjugation on K, so E is CM. Let sigma be its nontrivial
K-automorphism; sigma commutes with dagger.

Extend scalars to V_E=E tensor_K V and extend H by the Hermitian
rule using dagger. Write

    q_E(y)=av_E H_E(y,y).                                (1)

For x in V this equals q_K(x). The two embeddings of the
quadratic algebra diagonalize its action on V_E into two
orthogonal E-lines, with selfadjoint projectors P_+ and P_-:

    P_+ + P_-=1,       sigma(P_+)=P_-,
    H_E(P_+ y,P_- z)=0.                                (2)

Here sigma acts on the scalar-extension coefficients and fixes V.
It preserves q_E, since it commutes with dagger and permutes the
absolute embeddings in the normalized trace.

These projectors are exact acquired data. For any written
theta in E\K, let A_theta be its original K-linear action on V.
Choosing the plus site corresponding to the identity embedding,

    P_+=(A_theta-sigma(theta) I)/(theta-sigma(theta)),
    P_-=1-P_+.                                         (3)

The denominator is nonzero. This formula does not assert that
either projector preserves an integral lattice.

## 2. The projected-image theorem

Define the actual image lattice

    M=P_+ L subset ell_+=P_+ V_E.                       (4)

For every original x in V, equation (2) gives

    x=P_+x+sigma(P_+x),
    q_K(x)=q_E(P_+x)+q_E(sigma(P_+x))
          =2 q_E(P_+x).                                (5)

The map P_+ restricted to V is injective. If P_+x=0 for an
original x, applying sigma gives P_-x=0, hence x=0. Equivalently,
a nonsplit spectral line has no nonzero K-rational point.
Its source and target both have rational dimension 2n, so it is
a rational vector-space isomorphism onto ell_+.

Consequently M is a full ordinary lattice of rank 2n on that
E-line. Its exact inverse to the original lattice is the vector
trace

    Tr_(E/K)(y)=y+sigma(y),       y in M.                (6)

Equations (4)--(6) give the minimum and full-shell identities

    mu(M,q_E)=mu(L,q_K)/2,
    Min(L,q_K)={y+sigma(y): y in Min(M,q_E)}.             (7)

The same bijection transports every energy level with factor two.
Alternatively equip M with 2q_E to obtain an exact isometry with
no energy rescaling. Thus ANY certified exact minimum of this
actual projected image supplies an original minimum. There is
no additional site-capture premise and no two-times-minimum cap
needed for this theorem.

The proof uses orthogonality, sigma-invariance and the actual
image definition. It does not require a global free basis of L,
a principal ideal generator, or integral projectors. In the split
case one projector is not injective on V; retaining only that
image is not the theorem above.

## 3. Exact order, ideal and original-word readout

The scalar multiplier order of M is exactly the original order

    O=E intersect End_Z(L).                             (8)

Indeed for a in E its original action A_a satisfies
P_+ A_a x=a P_+x. If A_a preserves L, scalar a preserves M.
Conversely if aM is contained in M, injectivity in (5) identifies
the preimage of aP_+x uniquely with A_a x, so A_a preserves L.

Under the current unimodular hypothesis, this order is dagger-stable.
No maximal-order closure O_E M is taken. In particular (8)
retains the finite conductor conditions that can be lost by
replacing the projected image with a larger fractional ideal.

Choose any nonzero v_+ in ell_+. Writing M=I v_+ gives a full
fractional lattice I in E with actual multiplier order O, and

    2 q_E(z v_+)=av_E(w z z^dagger),
    w=2 H_E(v_+,v_+) >> 0.                             (9)

This is the same unary CM-order problem as the prior whole-lattice
transfer, in a spectral coordinate. Under that note's cyclic-vector
choice the coefficient lattice is its original I and w=2 beta.
The quadratic local multiplier argument proves I invertible over
O, but this does not make it a principal ideal or solve the weighted
minimum problem.

All data in (3)--(9) use a polynomial number of field operations,
rational linear solves, trace-pairing solves and integer normal
forms in degree 2n. The images of an original integer basis form
an exact ordinary basis of M; no saturation is needed. Their
written bit sizes and the readout cost are polynomial in n and
the original written data, with a fixed bit exponent, after the
already priced canonical acquisition.

In this image basis the Gram is exactly G/2 when the original
basis Gram is G; with the doubled metric it is exactly G.
Thus the transfer does not itself reduce ordinary dimension
or the original quadratic optimization problem.

This prices the representation and descent. It does not price
finding a minimum of an arbitrary weighted unary ideal over the
new possibly noncyclotomic CM order. The dyadic source may still
be used through its original rank-two R-presentation. Relabelling
the image as unary over E does not give an exact unary solver.
Similarly, the prescribed-generator algorithm requires a specified
norm and the appropriate ideal identity; it is not a minimization
algorithm for (9).

For the current constant-profile-six query, the acquired exact
I and beta must realize

    gamma=beta z z^dagger in Different(O/R)^(-1),
    gamma >> 0,       Tr_(E/K)(gamma)=6,       z in I.   (9a)

The [codifferent menu](TRACE_PROFILE_CODIFFERENT_MENU.md) acquires
this finite positive-value problem exactly, but its proved complete
fallback is exponential. Joint selection and realization of gamma
still lack a quasipolynomial total bound. Even after gamma is
specified, actual-order ideal allocations must be acquired before
prescribed-generator recognition applies: the cofactor
J=(z)I^(-1) is integral invertible and satisfies
J J^dagger=(gamma) Different(O/R). This is the precise remaining
cost in that branch, rather than a further trace-descent condition.

Subsequent [conductor-free allocation readout](CONDUCTOR_FREE_VALUE_ALLOCATION_READOUT.md)
now prices some of these value families completely: central gamma=k/2
in 2^{O(k)} fixed-polynomial input cost, and the acquired rational-
INTEGER-relative-norm slice in 2^{O(k^2)}. At six, these use at most
three central baselines and O(n) baselines across the rational-norm
slice. A supplied integral value has conductor-independent
exp(O(n log k/log(2n)+k)) readout. These results keep ORIGINAL I and
do not require small discriminant. General value selection and exact
optimization of the entire same-dimensional image remain unpriced in QP.

## 4. The older tower minimum identity

For the particular next dyadic field K'=K(eta), eta^2=zeta_(2n),
the relative integer basis is R'=R+eta R. The actual scalar
extension of any projective L is

    L'=R' tensor_R L=L+eta L.

With the extended Hermitian form and normalized trace, every
point has a unique coefficient expansion a+eta b, a,b in L, and

    q_(K')(a+eta b)=q_K(a)+q_K(b).                       (10)

Therefore mu(L')=mu(L), and every global extended minimum has
exactly one nonzero block. Reading that block recovers an original
minimum. This is the earlier positive theorem in
[quadratic extension fibers](../../QUADRATIC_EXTENSION_FIBERS.md#two-choices-of-extension).
The [exact coefficient-shell doubling construction](../../EXACT_COEFFICIENT_SHELL_DOUBLING.md)
additionally transports the whole first shell and grades below
(2-epsilon)mu into its specifically constructed coefficient-metric
module, with expected polynomial bit preparation and exact readout.

For a nonsplit line ell in V tensor_K K', every nonzero point
of ell intersect L' has both coefficient blocks nonzero. Thus
the extra estimate q_(K')(z)<=2mu(L) forces both blocks to be
original minima. Minimality INSIDE that line does not by itself
give this estimate. In contrast, the image theorem (7) already
determines the image minimum exactly and traces it back directly.

The earlier [symmetric extension correction](../../SYMMETRIC_EXTENSION_CORRECTION.md)
also transfers a whole original lattice exactly, but distinguishes
it from a larger orthogonally split ambient ideal. A minimum in
that overideal may require a nonzero affine closest-vector
correction to satisfy original membership. Its exact fiber-price
and stopping rules charge those corrections and the projected
lists; they do not make every ambient minimum an original one.

## 5. An exact orthogonal-site intersection counterexample

Take L=R^2 with the coefficient metric, so mu(L)=1, and take the
same K'/K as in (10), with dyadic n>=2. In V tensor_K K' put

    v=(2-eta,1+2eta),       ell=K' v.                   (11)

Its deck conjugate is sigma(v)=(2+eta,1-2eta). Direct Hermitian
calculation, using eta*bar(eta)=1, gives

    H(v,v)=10,       H(v,sigma(v))=0.                   (12)

Thus this is an orthogonal nonsplit pair, not an example that
fails the metric-compatibility premise.

The two coordinates of v generate the unit ideal of R'. Indeed

    2(2-eta)+(1+2eta)=5.

Modulo a hypothetical common prime divisor, eta would equal 2
in characteristic five. But eta^(2n)+1=0, whereas
2^(2n)+1=2 modulo five, since 2n is divisible by four. Hence no
such common prime exists. It follows exactly that

    ell intersect R'^2=R' v.                            (13)

For any r in R', equation (12) gives q_(K')(r v)=10 q_0(r).
The coefficient lattice R' has shortest vectors precisely its
signed monomials. Therefore every exact minimum of the ACTUAL
intersection (13) is plus or minus eta^j v and has energy ten.

The coefficient blocks of v in (10) are (2,1) and (-1,2), each
of energy five. Multiplication by any signed eta-power only
rotates these blocks or exchanges them. Thus both blocks of
EVERY site-intersection minimum have energy five, while the
original minimum is one. Neither coefficient projection nor
half-trace recovers an original minimum here. Unscaled trace
has still larger energy.

This does not contradict (7). The image M=P_+R^2 is a different
lattice from (13), and its minimum is 1/2 by (7). Nor is this a
counterexample to the acquired canonical-pair branch: its next
dyadic field is excluded there by the existing canonical relative
discriminant bound. It isolates the exact lattice distinction
that a tower-descent claim must retain.

The positive conclusion is therefore literal: solve the actual
projected-image minimum, then apply vector trace to obtain an
original minimum. In the profile-six route, the outstanding
selection and original-ideal realization are the explicit problem
(9a); no additional descent or site-capture lemma is needed for
this image.

Full saved-text reviews: author, root, proof auditor and results
auditor complete with PASS. The mathematical text is frozen.
