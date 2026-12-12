# Exact sharp products for intrinsic unary quadratics

For every written direction of the intrinsic unary quadratic pencil,
the sharp whole-ball score is an algebraic number in the ORIGINAL
maximal real field. It can be compared with one in deterministic
polynomial written-bit time, including equality. There is no radical
compositum, favorable-margin assumption, tensor-power search or fixed
precision UNKNOWN in this direction-level decision.

This strengthens the decision step of
[the proposed interval gate](EXACT_SHARP_QUADRATIC_NORM_GATE.md) on its
original unary, isometry-invariant input. The interval gate remains
valid for general binary Hermitian quadratics. Complete arithmetic of
the source value ideal and acquisition of the candidate direction are
separate requirements; this theorem does not force a successful
direction on an arbitrary input.

## Scope and linear-first orientation

Let E=Q(zeta_(2n)), with n>=4 a power of two. Put F=Q(w), w=zeta^2,
so [F:Q(i)]=m=n/4 and [E^+:Q]=2m. Let tau generate Gal(E/F):
tau(zeta)=-zeta. The source L is any actual O_E-ideal lattice, given
in a verified F-coordinate chart by z=x+zeta*y. It may be nonfree as
an O_F-module. Its original root isometry acts by

    T(x,y)=(w*y,x).

Write its local F-Hermitian metric in the linear-first convention

    h_F(x,y) = (x,y) H (bar(x),bar(y))^T,
    q = av_(F^+/Q)(h_F).

Verify the EXACT field identity T^T H bar(T)=H, in addition to
Hermitian symmetry and positive definiteness. It gives

    H00=H11=h,       H01=p,       H10=bar(p)=w*p.       (1)

An isolation perturbation preserving only F-scalars can destroy (1).
This theorem must not be applied to such a metric without checking
the displayed identity.

Define the E-element

    c=h+zeta*p.

It is real: bar(zeta)*bar(p)=bar(zeta)*w*p=zeta*p.
With z'=x-zeta*y, direct expansion gives

    h_F(x,y) = c*|z|^2/2 + tau(c)*|z'|^2/2.          (2)

At every complex embedding of F, the change (x,y)->(z,z') is
invertible. Positivity of H therefore makes c totally positive in
E^+. Equivalently, the two diagonal coefficients in (2) are positive
at every embedding.

## Takagi values in the original field

For a nonzero intrinsic pencil direction

    f=a*S+b*P,
    S=x^2+w*y^2,       P=x*y,       a,b in F,

set

    beta=a/2+b/(4*zeta).

Then, exactly,

    f=beta*z^2+tau(beta)*z'^2.                         (3)

Whitening the diagonal metric (2) shows that the two squared Takagi
values are

    u=4*beta*bar(beta)/c^2,
    tau(u)=4*tau(beta*bar(beta))/tau(c)^2.              (4)

Both lie in E^+ and are totally positive. Nonzero f implies beta!=0:
otherwise the F-linear independence of 1 and zeta gives a=b=0.
No analytic diagonalization is needed to compute (4).

In the notation of
[the exact quadratic power theorem](EXACT_BINARY_QUADRATIC_POWER_KERNELS.md),

    kappa=u+tau(u),       delta=u*tau(u),
    kappa^2-4*delta=(u-tau(u))^2.                      (5)

These identities can be verified by exact field arithmetic against
independently acquired kappa and delta. The nonnegative square root
in a real embedding is the absolute value of that embedding's
u-tau(u). It is not necessary to adjoin a separate radical for each
embedding.

## Galois pairs and one exact sharp-product element

Let K=E^+ with its reference embedding zeta+zeta^(-1)=2*cos(pi/n).
The group Gal(K/Q) consists of odd exponents modulo 2n, identified
under a~-a. Choose representatives 1<=a<n, a odd. Its restriction
map to Gal(F^+/Q) has kernel {1,tau}. On these real representatives,
tau pairs a with n-a. Thus the odd a satisfying 1<=a<n/2 form one
representative per pair, a list of size m.

For every such a, compute sigma_a(u) and sigma_a(tau(u)) exactly in
K. Determine the sign at the reference real embedding of

    sigma_a(u-tau(u)).

Select v_a=sigma_a(u) if that sign is nonnegative, and select
v_a=sigma_a(tau(u)) otherwise. Ties are harmless; in fact a tie at
one embedding implies the field element u-tau(u) is zero, hence all
pairs tie. Now multiply IN K:

    C_f = product_(odd 1<=a<n/2) v_a.                 (6)

At the reference embedding, (6) is exactly the product of the larger
Takagi squared value over all m embeddings of F^+. Replacing any
coset representative by its partner does not change the selected
real value. The selection pattern need not be Galois invariant;
nevertheless every selected factor and their product belong to K.
Consequently C_f has algebraic degree at most 2m, not a product of
independent quadratic extension degrees.

## Exact direction-level cutoff decision

Acquire the complete source value ideal J_f=<f(L)>_(O_F), as supplied
by the existing q-ordering/pencil arithmetic. Keep its absolute ideal
norm N_J=Norm_(F/Q)(J_f), a positive rational number for a fractional
ideal. The generator gamma_J of Norm_(F/Q(i))(J_f) has
|gamma_J|^2=N_J. The normalized outer norm is Gaussian integer-valued
on the actual source.

Multiplying the local bounds from (4), followed by AM--GM for the m
local energies, gives

    |Norm_(F/Q(i))(f(v))/gamma_J|^2
         <= C_f*q(v)^(2m)/N_J.                       (7)

Thus form the single K-element

    A_B=B^(2m)*C_f/N_J-1.                            (8)

An exact negative sign proves f(v)=0 for every original word through
energy B. An exact zero or positive sign means this particular sharp
whole-ball test does not pass. Equality is decided, not labelled an
unresolved numerical margin.

The original quadratic and its original saturated children supply
readout. The exponent 2m, ideal and chart are unchanged from the
previous Fock/power tests. A negative comparison (8) does not require a
numerically large tensor power to become a valid zero certificate.

For this fixed direction, the previously proved bounds

    rho^s <= score_s <= (2s+1)^m*rho^s,
    rho=B^(2m)*C_f/N_J,

also show: rho<1 exactly when some same-variable Fock power passes;
rho>=1 rules out every such power. This equivalence does not assert
a polynomial numerical passing power, a successful direction, or
uniform coverage of the original SVP problem.

## Polynomial bit cost without a margin promise

All automorphisms are explicit substitutions zeta->zeta^a in the
dyadic power basis; on E they act by signed coefficient permutations.
Field multiplication, inversion, conversion to the real subfield,
and the O(n) products in (6) have polynomial bit cost and polynomial
output height in n and the written input height. The same holds for
forming B^(2m) and (8). No independent primitive-element constructions
are used.

For completeness, exact real signs can be acquired without assuming
a lower bound on a favorable margin. Test whether a K-element v is
zero by its exact coefficient vector. Otherwise clear its rational
denominators to obtain nonzero b=d*v in O_K. In the explicit integral
real cyclotomic basis, a rational M>=1 bounding every conjugate |b|
is acquired from the sum of coefficient magnitudes (each nonconstant
cosine-basis element has magnitude at most two). Since the absolute
field norm of b is a nonzero integer,

    |v| >= 1/[d*M^([K:Q]-1)]                         (9)

at the reference embedding. The logarithm of this separation bound
is polynomial in n and the written coefficient height.

Use exact rational Sturm isolation of the real primitive element,
refining its reference root until rational polynomial evaluation
error is below half (9). A coefficient-based derivative bound on
[-2,2] supplies a polynomial bound on the needed root precision.
Standard rational bisection and Sturm operations therefore terminate
in polynomial written-bit time. This is an exact algorithmic sign
test, not a predeclared precision ceiling. The norm bound proves
termination even for extremely small nonzero scores. If the score
is exactly zero, the earlier coefficient test already detects it.

The accepted certificate may retain field identities (1)--(5), the
automorphism list, all pair signs, product (6), normalization (8),
and exact root-isolation/sign witnesses. An independent verifier can
check every step using rational and number-field arithmetic. Source
value-module/ideal acquisition and candidate search are charged
separately, and a computational timeout is still reported as failure
to complete the operation, not as a mathematical zero or refusal.

## Status and limits

The parent proposed the structural observation. The peer and proof
auditor independently derived the metric orientation, factors,
Galois-pair indexing and polynomial-height sign argument before this
write. The auditor then completed full saved-text review of (1)--(9),
tie handling, cutoff/power equivalence and exact sign termination;
see the [independent audit](EXACT_UNARY_SHARP_PRODUCT_INDEPENDENT_AUDIT.md).
The parent also completed full-text review of the theorem and audit,
including all factors, representatives, exact equality, product height
and norm-separation termination. No candidate value, interval,
power or norm was evaluated; no historical executable, frozen artifact
or previously signed-off theorem note was changed.
