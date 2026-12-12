# Independent analytic classification of the saved quadratic directions

This review uses only exact comparisons of saved base scores and
quadratic invariants. It evaluates no new candidate power or field
norm, and does not replay an experiment. The fixed powers 2,4,8 and
their frozen UNKNOWN outcomes remain unchanged.

## General lower and upper filters

Write m=[F:Q(i)]=[F:Q]/2. At each real embedding the Takagi invariants
are u,v>=0, kappa=u+v and delta=u*v. The exact squared Fock norm obeys
T_s>=max(u,v)^s>=(kappa/2)^s. Multiplying over the m embeddings and
using J_(f^s)=J_f^s gives

    score_s >= (score_1/2^m)^s.                       (1)

The denominator is Norm_(F/Q)(J_f)^s, with no extra squaring. Thus
score_1>=2^m excludes every positive power of this fixed ray at the
same cap. Multiplication of f by a nonzero F-scalar changes the local
norm and ideal by canceling factors, so the conclusion applies to the
corresponding projective direction as well.

The sharper finite-s filter in
[the quadratic-power theorem](EXACT_BINARY_QUADRATIC_POWER_KERNELS.md)
also checks. For p_s=binomial(2s,s)*T_s the generating series is
(1-4*kappa*z+16*delta*z^2)^(-1/2). Its derivative in delta is
-8*z^2*(1-4*u*z)^(-3/2)*(1-4*v*z)^(-3/2), whose coefficients are
nonpositive. At fixed kappa, T_s is minimized at delta=kappa^2/4.
The series then becomes (1-2*kappa*z)^(-1), proving

    T_s >= kappa^s*2^s/binomial(2s,s),
    score_s >= score_1^s*(2^s/binomial(2s,s))^m.       (2)

There is also an upper bound without a growing dimension factor.
Write lambda=max(u,v), mu=min(u,v). Each coefficient in

    T_s=sum_(k=0)^s
      [binomial(2k,k)*binomial(2s-2k,s-k)/binomial(2s,s)]
      *lambda^(s-k)*mu^k

is at most one by Vandermonde's identity. If lambda>mu, then
T_s<=lambda^s/(1-mu/lambda). Therefore score_s<=C*rho_sharp^s, where

    C=product_sigma lambda_sigma/sqrt(kappa_sigma^2-4*delta_sigma).

At a repeated Takagi value this finite C is unavailable; the earlier
(2s+1)^m bound remains valid.

## All saved degree-32 rows are excluded for every power

The coefficient field in the degree-32 input has degree 16 over Q,
so m=8 and the threshold in (1) is 256. Exact comparisons of all 32
base scores in [the prior case](../../../code/research-audits/global-unconditional-audit-2026-12-06/unary-trace-square-acquisition/run/case_1.json)
show that their minimum, attained by rows 0 through 15, is

    S_min=538095715894003963508981497856/23725150497409.

Its numerator minus 256 times its denominator is
538095715893997889870454161152>0. The other sixteen scores are
larger. Every saved row 0 through 31, and every nonzero F-scalar
multiple, therefore fails for EVERY positive power at cap 8.
These are 32 listed rows, not necessarily 32 distinct projective rays.
This conclusion preserves different mixtures, tensors of different
quadratics, new value corrections and restricted domains.

## The degree-eight directions have two different behaviors

Here F=Q(zeta_8), m=2. Row numbers are zero-based in
[the immutable power records](../../../code/research-audits/global-unconditional-audit-2026-12-06/unary-trace-square-powers/run/results.json).
Rows 0,1,4,6 have

    kappa=(24070-(3201/2)*sqrt(2))/638401,
    delta=(801/8-5*sqrt(2))/638401.

The constant coefficient of 3*kappa^2/16-delta is positive and its
real-field norm is 4604401/417337176884224>0. It is positive at both
embeddings. Thus lambda_sigma>=3*kappa_sigma/4 and

    score_s >= [(9/16)*(1165752/638401)]^s > 1,

because 9*1165752-16*638401=277352>0. These four rows fail for every
positive power at the saved cap 6.

The attempted blanket extension to all eight rows FAILED. The first
all-eight symbolic assertion stopped at row 2; that failure is retained
in the review tool record. Rows 2,3,5,7 instead have

    kappa=(48301+3167*sqrt(2))/1276802,
    delta=(2243+1482*sqrt(2))/10214416.

For these rows the norm of 3*kappa^2/16-delta is
-35976527/1669348707536896<0. The proposed 3/4 pointwise ratio fails
at one embedding. Declines at powers 2,4,8 cannot be promoted to an
all-powers conclusion for these directions.

## Positive margin and a sufficient fixed power for rows 2,3,5,7

These four rows have identical kappa,delta, cap 6 and ideal norm one.
Let lambda_+ and lambda_- be their larger Takagi squared values at
positive and negative sqrt(2). Exact rational sign tests give

    lambda_+ < 9/400,       lambda_- < 17/500,
    sqrt(kappa_+^2-4*delta_+) > 3/1000,
    sqrt(kappa_-^2-4*delta_-) > 33/1000.              (3)

Write a test expression as A+B*sqrt(2). These exact data certify (3):

| Expression | A | B | A^2-2B^2 |
|---|---|---|---|
| `(9/400)^2-(9/400)*kappa_++delta_+` |`-12801319/102144160000`|`45597/510720800`|`-3842639/16343065600000000`|
| `(17/500)^2-(17/500)*kappa_-+delta_-` |`7132757/79800125000`|`-19393/319200500`|`6054449/9975015625000000`|
| `kappa_+^2-4*delta_+-(3/1000)^2` |`226610231468791/407555836801000000`|`-160042937/407555836801`|`306003810780881/407555836801000000000000`|
| `kappa_-^2-4*delta_--(33/1000)^2` |`-213550072276289/407555836801000000`|`160042937/407555836801`|`-47747294522911/1410227809000000000000`|

All four expressions are positive. In the first and fourth, B>0, A<0
and the norm is negative. In the other two, A>0 and the norm is
positive. The proposed upper roots exceed kappa/2 as well: the first
difference has positive constant coefficient 915509/255360400 and
positive norm 998681/102144160000; both coefficients of the second
difference are positive. Positivity of the quadratic there therefore
places each bound above the larger root.

Consequently the exact sharp product is strictly below one:

    rho_sharp=6^4*lambda_+*lambda_-
       < 12393/12500 < 1,
    C < (9/400)/(3/1000)*(17/500)/(33/1000)=85/11.

A deterministic sufficient fixed power is **S=256**. Put
r=12393/12500. The first six binomial terms prove

    r^(-128)
      > sum_(k=0)^5 binomial(128,k)*(107/12393)^k > 3.

After multiplication by 12393^5, the excess of the finite sum over
three is the positive integer 795955038767256846. Hence

    score_256 < (85/11)*r^256 < 85/99 < 1.           (4)

No score at power 256 was evaluated here. Equation (4) is a symbolic
sufficient certificate and can fix a separate next operation before
execution. It does not amend or rerun the old power menu. The tested
base and powers 2,4,8 are compatible with eventual success on these
four directions. This power bound alone does not determine a child
minimum; the following original-coordinate argument closes this input.

For an independent check at that later fixed power, row 2 is a scalar
multiple b*x*y. With q=H^(-T), direct duplicated-monomial contraction
gives the O(S)-term formula

    T_S=|b|^(2S)/binomial(2S,S)
      *sum_(k=0)^S binomial(S,k)^2
        *(q11*q22)^k*|q12|^(2(S-k)).                 (5)

Counting permutations with k diagonal pairings of each type gives
(S!)^2*binomial(S,k)^2, followed by normalization by (2S)!.
Thus (5) is independent of the two-invariant recurrence. Exact source
ideal powers and original-quadratic readout remain mandatory.

## Analytic closure of the saved degree-eight input

The parent supplied the following child-Gram argument. Independent
read-only comparisons confirm every matrix binding to original case_0
(SHA-256
`79ad31251b3ac1a3e587b8cd935151651360754acb28a2445ac4cbb6dadaf0f9`).
The saved cyclic chart is the coordinate permutation
(0,2,4,6,1,3,5,7), and J is the standard signed cyclic shift. Row 2
is exactly b*x*y with b nonzero; its full value ideal has norm one.

The strict SHARP bound rho_sharp<1 already forces f=0 on every
original word through cap 6, without computing T_256. Its normalized
Gaussian norm value is integral and has squared modulus less than one.
Thus x=0 or y=0. Both original-coordinate intersections are direct
coordinate summands, hence saturated. J maps the even summand to the
odd one, and both child Grams are

    B=[[7,1,0,-1],[1,7,1,0],[0,1,7,1],[-1,0,1,7]].

For an integer child vector z,

    z^T B z = 5*sum_j z_j^2
      +(z0+z1)^2+(z1+z2)^2+(z2+z3)^2+(z3-z0)^2.

Coefficient squared norm at least two therefore gives energy at least
ten. Unit coordinate vectors have energy seven, so each child has
exact minimum seven. This excludes every original nonzero word through
six. The original integral Gram has the existing word e0 of energy
seven; consequently this input has **exact minimum seven**.

This is a new analytic continuation from saved invariants and original
matrices. It does not relabel either frozen run, whose implemented
outputs remain UNKNOWN. No child enumeration, reduction, field norm,
or candidate power was replayed. A separately frozen power-256
implementation may verify the same conclusion independently.

The parent full-read and approved the sharp-margin argument. The peer
independently checked the four sign certificates, upper-root conditions,
Vandermonde prefactor and sufficient power bound, including an alternative
elementary logarithmic proof of r^256<1/9. The final original-coordinate
matrix bindings and signed-square child argument were independently
checked by the proof auditor. No candidate power was evaluated in these
mathematical reviews.
