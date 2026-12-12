# Independent review of the shared-field sign certificate

The complete [shared-field sign note](STURM_TARSKI_SHARED_FIELD_SIGN_CERTIFICATES.md)
passes independent mathematical review. The starting numerator is
p' times g, the remainders carry minus signs, and every normalization
scale must be positive. The method decides each sign using the same
reference-root interval, without candidate-dependent interval refinement.
No field element, root interval or candidate was evaluated in this review.

## Variation identity and endpoint zeros

Let p be the specified monic irreducible minimal polynomial and let
g be reduced modulo p. A zero g gives the exact zero field element.
Otherwise gcd(p,p'g)=1 in characteristic zero. The first remainder
is nonzero, and a strictly decreasing signed Euclidean chain ends
in a nonzero constant.

Suppose its certificate identities are

    p'*g = q0*p + c0*f1,             c0>0,
    f_(i-1) = qi*fi - ci*f_(i+1),    ci>0,

with f0=p. At a root alpha of p, f1(alpha) has the sign of
p'(alpha)*g(alpha). Crossing alpha changes the first pair's variation
by a DROP of sign(g(alpha)). This checks the convention

    V(l)-V(r)=sum_(p(alpha)=0, l<alpha<r) sign(g(alpha)).

At a zero of an internal fi, its two neighboring values are nonzero
and opposite. Their two-edge variation is therefore one on both sides,
regardless of the sign of fi. Deleting that zero gives the same one
variation. Adjacent terms cannot vanish together because their gcd is
one. The argument also handles several nonadjacent zeros at the same
point: deletion preserves the common limiting total variation.

In particular internal zeros at l or r are allowed and must be deleted,
not assigned an arbitrary sign. The endpoints must remain nonroots of
p. The final constant never vanishes. These conditions are exactly
what is needed to use endpoint variations without one-sided symbolic
perturbations. With exactly one p-root in (l,r), the difference is
sign(g(theta)) and must be +1 or -1 for a nonzero g.

## Certificate verification and cost

The checker can verify polynomial identities, positive scales, strict
degree decreases and the final constant using independent rational
polynomial multiplication and equality. It need not repeat the
producer's polynomial divisions. Exact endpoint evaluations supply
the signs and variations. The separate ordinary Sturm certificate
proves that the shared interval contains only the distinguished
largest root and has no p-root to its right in (-2,2).

For a polynomial written-bit bound, use primitive positive-content
normalization after each remainder, or a sign-corrected subresultant
algorithm. Primitive remainder coefficients are bounded by the usual
subresultant determinant bounds. Quotients and the positive scales
then also have polynomial written height. Arbitrary unnormalized
rational remainder scaling is not automatically covered by that
complexity claim. All construction, certificate size and verification
work must be charged.

The argument applies equally to g=1 for ordinary root counts.
Reference-root isolation is field-dependent preprocessing and remains
separate from the per-comparison signed chains. A runtime interruption
is an incomplete computation; it is never mathematical equality or
a refused direction.

For the intrinsic branch decisions, one further exact reuse is valid.
Convert g=u-tau(u) once and evaluate its ONE signed chain at all eight
positive-root intervals of p16. Order those intervals by decreasing
root and associate them with a=1,3,...,15, since their roots are
2*cos(a*pi/32). Require one root in each interval, pairwise disjointness,
containment in (0,2), and a total positive-root count of eight. Then
g at the a-th root is exactly sigma_a(g) at the reference root. The
normalized final product needs its own chain only at the largest-root
interval. Thus each nondegenerate row needs two chains rather than
nine; all zero shortcuts and endpoint rules remain unchanged.

## Proposed control coverage

For E=Q(zeta_64), the representative list is odd 1<=a<16.
The intrinsic canonical control S+2P has u-tau(u)=2*theta and hence
positive branch signs at every representative. It tests nonzero sign
chains but not the negative selector branch.

The same-cost alternative S+2*w^2*P has

    u=2+C3(theta),        tau(u)=2-C3(theta),
    C3(X)=X^3-3X.

The signs are positive at a=1,3,5 and negative at a=7,9,11,13,15,
because C3(2*cos(a*pi/32))=2*cos(3*a*pi/32). Its value ideal is
still the unit ideal, witnessed by (1,0), and its sharp product is
at least 2^8. This is a symbolic pre-implementation control refinement,
not a numerical evaluation or change to a sealed experiment.
