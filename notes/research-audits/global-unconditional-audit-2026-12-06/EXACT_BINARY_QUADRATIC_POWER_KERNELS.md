# Exact common-variable powers of a binary quadratic

A written binary quadratic has a two-invariant recurrence for every
same-variable Fock power. It uses O(s) field operations through power
s, without expanding the degree-2s tensor. Its exact source value
ideal simply raises to the s-th power, and its zero-set readout stays
the original quadratic readout. This strengthens the evaluation cost
of the general [power amplification theorem](HOLOMORPHIC_TENSOR_POWER_AMPLIFICATION.md);
it does not force a favorable sharp capacity or select a successful
quadratic on an arbitrary input.

## Conventions and two acquired invariants

Let F be a dyadic CM field containing Q(i), with [F:Q(i)]=m, and
let h(z)=z^T H*bar(z) be a positive binary F-Hermitian form. The
original real energy is q=av_(F^+/Q)(h). The source is any actual
rank-two O_F-module L, including a nonfree module. Give

    f(z)=z^T A*z,           A=A^T in F^(2 by 2).

For the equivariant pencil f=a*(x^2+w*y^2)+b*x*y, use

    A=[[a,b/2],[b/2,a*w]].                            (1)

Let kappa in F^+ be its degree-two normalized local Fock squared norm
with respect to h, acquired by the existing exact quadratic contraction.
Also acquire

    delta=(det(A)*bar(det(A)))/(det(H)^2).            (2)

Both invariants are exact field elements; delta is nonnegative at every
real embedding. Zero f is discarded or treated separately.

At one complex embedding, whiten h and Takagi-diagonalize the symmetric
quadratic. This is used only to prove the formulas, not executed as an
algebraic-number operation. In unitary coordinates

    f=alpha*X^2+beta*Y^2,
    u=|alpha|^2, v=|beta|^2, kappa=u+v, delta=u*v.

The determinant formula (2) follows because whitening multiplies
|det(A)|^2 by det(H)^(-2). It is unaffected by the stated linear-first
Hermitian convention. All computation below remains in F^+.

## Exact recurrence

Let T_s be the normalized degree-2s local Fock squared norm of f^s.
The monomial convention is ||X^(2k)Y^(2s-2k)||^2=1/binomial(2s,2k).
Therefore

    T_s=sum_(k=0)^s binomial(s,k)^2/binomial(2s,2k)
                         *u^k*v^(s-k).                (3)

In particular T_0=1, T_1=kappa. For s>=1,

    T_(s+1)=kappa*T_s
         -[4*s^2/((2s-1)*(2s+1))]*delta*T_(s-1).      (4)

To prove (4), put c_s=binomial(2s,s) and p_s=c_s*T_s. The coefficient
identity in (3) gives

    sum_s p_s Z^s
       =(1-4uZ)^(-1/2)*(1-4vZ)^(-1/2)
       =(1-4*kappa*Z+16*delta*Z^2)^(-1/2).

Differentiating formally and comparing coefficients yields
(s+1)p_(s+1)=2*kappa*(2s+1)p_s-16*delta*s*p_(s-1).
Using c_(s+1)/c_s=2*(2s+1)/(s+1) proves (4). No choice of square
roots, Takagi factors, or separately enlarged sample fields is needed.

For example T_2=kappa^2-(4/3)*delta and
T_3=kappa^3-(12/5)*kappa*delta. If delta=0, T_s=kappa^s exactly.
If both u and v are positive, T_s<kappa^s for every s>=2; this follows
directly from (3), since its mixed coefficients are smaller than the
corresponding coefficients of (u+v)^s. Thus the recurrence reacquires
the shared-variable contraction rather than multiplying the old norm.

## Exact arithmetic normalization and threshold score

Acquire the actual value ideal J_f=<f(L)>_(O_F), for example with
the complete binary q-ordering operation. Every prime valuation of
the value ideal of f^s is s times the corresponding minimum valuation
of f. Thus

    J_(f^s)=J_f^s                                     (5)

exactly, including fractional ideals. There is no new fixed divisor
on the individual power ray. This does not say that mixtures of
different powers or products have no additional joint value divisions.

Let D_f=Norm_(F/Q(i))(J_f), a Gaussian fractional ideal, and retain
its exact generator. Its squared complex magnitude is the positive
rational number Norm_(F/Q)(J_f). The Gaussian polynomial
Norm_(F/Q(i))(f^s), divided by the generator of D_f^s, is integer-valued
on L. The compact product-space Fock/AM-GM bound therefore has score

    score_s = Norm_(F^+/Q)(T_s)*B^(2*m*s)
                         /Norm_(F/Q)(J_f)^s.           (6)

Every quantity in (6) is acquired exactly. A strict score_s<1 proves
f(z)^s=0, hence f(z)=0, for every original word through energy B.
Use the ORIGINAL quadratic for readout. In particular an equivariant
quadratic in the [unary descent pencil](EQUIVARIANT_UNARY_POLYNOMIAL_DESCENT.md)
still gives at most one pair of isometric lower-field line children;
raising s does not multiply the branch count.

The formula is valid for varying H across embeddings and nonfree L.
The analytic recurrence uses the ambient Hermitian form; source
integrality is supplied by J_f on the actual module. An approximate
ideal, separate coordinate normalization, or a different source lattice
cannot replace (5).

## Price and exact extent of amplification

There are also generic analytic refusal filters. Since
lambda_max>=kappa/2 at each embedding,

    score_s >= (score_1/2^m)^s.                       (7a)

Thus score_1>=2^m rules out EVERY same-variable power of this fixed
quadratic. The converse is not asserted: a rank-one quadratic has
delta=0 and score_s=score_1^s.

For each finite s a sharper lower bound is

    T_s >= kappa^s*2^s/binomial(2s,s),
    score_s >= score_1^s
                    *(2^s/binomial(2s,s))^m.          (7b)

At fixed kappa, differentiate the generating series for p_s with
respect to delta. Its derivative is
-8*Z^2*(1-4*kappa*Z+16*delta*Z^2)^(-3/2). The remaining coefficients
are nonnegative: factor the last series as
(1-4uZ)^(-3/2)*(1-4vZ)^(-3/2). Hence T_s decreases with delta on
0<=delta<=kappa^2/4 and is minimized at u=v=kappa/2. There the
original generating series is (1-2*kappa*Z)^(-1), proving (7b).
These are analytic bounds only. They neither add test powers nor
change a predeclared experiment's candidate list or protocol.

Computing T_0,...,T_S uses O(S) field additions and multiplications.
The rational denominators and field-coordinate heights have polynomial
growth in S, log(S+1), field degree and the original written height.
Computing norms and the rational comparisons in (6) also has polynomial
written-bit cost. Numerical S and the expanded output bit lengths are
charged; this is not a polynomial-in-log(S) claim. A predeclared power
menu can reuse the one recurrence and test every supplied candidate.
No favorable candidate or power is silently selected using an answer.

At each real embedding, the exact sharp local coefficient is

    lambda_max=(kappa+sqrt(kappa^2-4*delta))/2=max(u,v).

The elementary Fock/sphere comparison gives

    lambda_max^s <= T_s <= (2s+1)*lambda_max^s.

Let rho_sharp be the product of these local lambda_max values, multiplied
by B^(2m)/Norm(J_f). Then

    rho_sharp^s <= score_s <= (2s+1)^m*rho_sharp^s.      (7)

If rho_sharp<=1-eta for a supplied positive margin eta, numerical
S=O((m/eta)*log(m/eta+2)) suffices for a passing power. If
rho_sharp>=1, no power of this fixed quadratic passes this whole-ball
bound. These statements price convergence; they do not supply a
uniform margin or replace coefficient/dictionary acquisition. Likewise
the recurrence is not by itself a convex optimization oracle over
arbitrary F-valued quadratic coefficients.

This note is an exact symbolic derivation. No saved candidate was
evaluated, no experiment was run, and no frozen file was changed.
The parent proposed (4); the peer independently verified it by the
generating-function calculation. The parent and proof auditor then
completed independent full-text reviews of the recurrence, determinant
orientation, ideal powers, threshold score, convergence bound and costs.
