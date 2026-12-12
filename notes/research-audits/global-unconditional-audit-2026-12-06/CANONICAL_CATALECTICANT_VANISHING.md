# A canonical-submodule criterion for catalecticant vanishing

A sufficiently small-rank first canonical submodule of a binary
invariant-power lattice has an identically singular middle
catalecticant. The criterion below includes the arithmetic cost of
polarization. It applies to projective, possibly nonfree, unimodular
binary inputs and can be checked by exact rational arithmetic.
Vanishing acquires low-degree apolar recurrences; it does not by
itself make their factors split over the original field or cover
an original minimum direction.

The root, proof auditor, Socratic peer and as-of auditor completed
full saved-text review and returned PASS. This note
uses the all-rank tensor-semistability statement of the November 2026
Chen--Yuan preprint, explicitly identified below; no independent
formal audit of that theorem is claimed. No mathematical program,
source routine or experiment was executed.

## The projective input and its determinant-valued polynomial

Let n>=4 be dyadic, K=Q(zeta_(2n)), and R=O_K. Let L be an integral
unimodular marked projective R-module of rank two, with positive
Hermitian metric H and ordinary normalized-trace Gram G_L. Thus
det(G_L)=1. Global freeness over R is not required. For s>=1 set

    k=2s,       d=s+1,       M=2s+1,
    Gamma=Gamma_R^(2s)L=(L tensor_R ... tensor_R L)^(S_(2s)),
    P_m=product_(i=0)^m binomial(m,i),
    a_m=P_m^(1/(m+1)),             C_s=d a_s^2.             (1)

All tensor products of R-modules below are balanced over R.

Gamma carries the inherited tensor metric and the single scalar
marking, not the symmetric quotient metric. In a local R-basis
e_1,e_2 of L, write E_i for the orbit sum with i copies of e_2 and
2s-i copies of e_1. For T=sum_i a_i E_i define

    D(T)=det(a_(i+j))_(0<=i,j<=s).                           (2)

This notation temporarily uses local coordinates. Under the natural
action T -> Gamma^(2s)(B)T, the scalar polynomial transforms by the
GL_2 relative-invariant character det(B)^(s(s+1)). Equivalently, (2) times
(e_1 wedge e_2)^(sd) is an intrinsic polynomial law

    D: Gamma --> Dline=(det_R L)^(sd),
    degree(D)=d.                                           (3)

For example the transformation follows by viewing the middle
catalecticant as a bilinear form on degree-s covectors: it transforms
by congruence with Sym^s(B), whose determinant is
det(B)^(s(s+1)/2). Its determinant therefore has weight sd.
The coordinate polynomial has integral coefficients on every local
basis. A change of basis uses the inverse matrix on coordinates,
whose character cancels the change of the wedge-basis factor in (3).
Thus (3) glues without a principal-basis assumption.

Give Dline its induced determinant metric. Its normalized ordinary
determinant is one because L is unimodular. The same local calculation,
including the coefficient ideals of a projective pseudo-basis, gives

    det(G_Gamma)=det(G_L)^(s(2s+1)) P_(2s)^n,
    nd(Gamma)^2=a_(2s).                                    (4)

Here nd is ordinary covolume raised to the reciprocal of ordinary
rank. For a pseudo-basis L=I e_1 direct-sum J e_2, the degree-2s
coefficient ideals are I^(2s-i)J^i. Their norm factors in (4) are
exactly the corresponding powers of the determinant ideal of L.
The formula therefore does not drop nonfree ideal-class information.

## A valid Frobenius bound and the symmetric functional norm

At a complex embedding first choose orthonormal coordinates for H.
The weighted catalecticant is

    A(T)_(i,j)=sqrt(binomial(s,i)binomial(s,j)) a_(i+j).

Vandermonde's binomial identity gives

    ||A(T)||_F^2
       =sum_(l=0)^(2s) binomial(2s,l)|a_l|^2=||T||^2,
    det A(T)=P_s D(T).

The arithmetic-geometric mean inequality on its squared singular
values consequently gives

    ||D(T)||_(Dline)^(2/d) <= ||T||^2/C_s.                  (5)

The determinant-line metric makes (5) invariant under changing back
to the input chart. This is a valid upper bound; its optimality or
attainment for every s is not asserted.

Let S be the saturated first canonical submodule of Gamma, of
R-rank j, and put

    delta=nd(S)^2 <= a_(2s),
    B_(j,d)=binomial(j+d-1,d).                              (6)

S is projective and semistable. Its canonical rational space is
K-linear because the scalar marking is an isometry. Restrict D to
S_K and take its unique symmetric d-linear polarization p, normalized
by p(x,...,x)=D(x). On the complex unit sphere in S_sigma, with
normalized probability measure, the
Bombieri/Hilbert norm identity is

    ||p_sigma||_Hilbert^2
       =B_(j,d) integral_sphere ||D(x)||_(Dline)^2.

Combining this identity with (5) gives the placewise bound

    ||p_sigma||_Hilbert^2 <= B_(j,d) C_s^(-d).               (7)

This norm is the norm of the corresponding scalar-valued linear
functional on the FULL Hilbert tensor product S_sigma^tensor d.
The distinction matters for the integral structure in the next step.

## Polarization denominators and the exact vanishing criterion

Define the positive integer

    c_(d,j)=lcm_{alpha_1+...+alpha_j=d}
                        binomial(d;alpha_1,...,alpha_j).    (8)

If a degree-d polynomial has integral coefficients in j coordinates,
then its normalized symmetric polarization on an ordered basis tuple
of multiplicity alpha is its polynomial coefficient divided by the
multinomial in (8). Thus c_(d,j) p is integral on S^tensor d.
This argument is applied at every prime to a basis of the projective
module S and a generator of Dline. Membership in the global target
module follows by localization. Neither S nor Dline must be free.

It is COEFFICIENT integrality, not merely integer-valuedness, that
justifies the smaller multiplier (8). In this application coefficient
integrality follows by restricting the integral polynomial law (3)
along S subset Gamma. For a general polynomial known only to be
integer-valued, the finite-difference formula still clears its
polarization by d!, but (8) is not justified by that weaker premise.

Use tensor semistability for the Hermitian projective module S.
Then S^tensor d is semistable of normalized determinant delta^(d/2).
This is the all-rank finite-family consequence of
[Chen--Yuan, Theorem 1.2](https://arxiv.org/html/2611.28474v1#S1.SS4).
The earlier [Bost--Chen Theorem B](https://arxiv.org/pdf/1203.0216)
proves the rank-product-at-most-nine case; that restricted theorem
alone is not sufficient for arbitrary j and d here.

Suppose c_(d,j)p is nonzero. Its integral image is a nonzero
submodule of Dline, hence has normalized determinant at least one
in the target metric. In the metric induced as a quotient of
S^tensor d, its normalized determinant is at most delta^(d/2):
this follows from the semistability bound on the kernel as a submodule
and the determinant
identity for the exact sequence. Comparing the two metrics by (7)
therefore yields

    1 <= c_(d,j) sqrt(B_(j,d)) (delta/C_s)^(d/2).

Consequently the strict criterion

    c_(d,j)^2 B_(j,d) delta^d < d^d P_s^2                 (9)

forces D|S to be identically zero. We used C_s^d=d^d P_s^2.
No approximate-short-vector factor is inserted in (9): the argument
uses the canonical semistable submodule itself. It also makes no
algorithmic call on the full balanced tensor product S^tensor d.

The criterion has an exact rational test. Write G_S for an ordinary
Gram of S, of rank nj, so delta=det(G_S)^(1/(nj)). Equation (9) is
equivalent to

    (c_(d,j)^2 B_(j,d))^(nj) det(G_S)^d
       < (d^d P_s^2)^(nj).                                (10)

All quantities in (10) are rational or integral and explicitly
acquired. Clear their written denominators and compare integers.
No root approximation, favorable separation margin or adaptive
precision promise is needed. Equality does not certify vanishing
by this strict test.

## A nontrivial small-rank range, and the full-bank denominator

The lcm in (8) divides d!, and equals d! whenever j>=d. A convenient
bound for smaller j is

    c_(d,j) divides lcm(1,...,d)^(j-1),
    c_(d,j) <= 4^((d-1)(j-1)).                             (11)

For each prime, write the multinomial valuation as
sum_(a>=1)(floor(d/p^a)-sum_i floor(alpha_i/p^a)). Each summand
is at most j-1 and vanishes when p^a>d. This proves the divisibility.
The elementary lcm bound used in the second inequality is also
proved in the
[binomial-denominator audit](BALANCED_TENSOR_WEAK_WORD_READOUT.md#a-binomial-denominator-bound-controls-every-canonical-slope).

For clarity, the correct asymptotic constant is

    log a_m=m/2-(1/2)log m+1/2-(1/2)log(2pi)
                       +O(log m/m),
    C_s/a_(2s) ~ sqrt(e s/pi).                             (12)

Indeed log a_m=-log(m!)+(2/(m+1))sum_(i=1)^m i log i.
Stirling's formula and Euler--Maclaurin summation give (12).

For each fixed j, (11), (12) and delta<=a_(2s) show that (9)
holds for all sufficiently large s. A uniform growing-rank example
is

    j <= log(s)/(8 log 4)                                  (13)

for sufficiently large s, with natural logarithms. The d-th root
of c_(d,j)^2 is at most s^(1/4), while
B_(j,d)^(1/d)=exp(O((log s)^2/s)); the available ratio in (12)
grows as a positive constant times sqrt(s). This proves the strict
inequality eventually. For any concrete input, use (10), not an
unquantified asymptotic cutoff.

The factorial loss on the FULL bank is genuine. The determinant (2)
contains

    a_0 a_2 ... a_(2s)

with coefficient one. The identity permutation is its only source:
the required extreme sums zero and 2s force the first and last
diagonal choices, and stripping them repeats the argument. Therefore
the normalized polarization evaluated on E_0,E_2,...,E_(2s) is
1/d!. On a free local chart this is an actual denominator, not just
an upper bound. On the full rank-M bank, or for the universal bound
when j>=d, its squared d-th-root cost is Theta(d^2), exceeding the
Theta(sqrt(s)) gain in (12). Total determinant control alone therefore
does not make criterion (9) uniform over all possible canonical ranks.
This does not exclude stronger bounds on a particular restricted
polynomial, other integral lifts, or a different arithmetic bank.

## Acquisition, independent validation and the coverage limit

The complete Gamma module and inherited metric are acquired from
the original marked lattice using the existing
[divided-power/HNF supplier](DIVIDED_POWER_Q_ORDERING_VALUE_ACQUISITION.md).
Its proof uses a split surjection from a free source module, so it
includes projective nonfree inputs. It does not assume a supplied
principal basis. The determinant metric and scalar marking here are
the same as in the
[balanced-tensor audit](BALANCED_TENSOR_WEAK_WORD_READOUT.md).

For s=O(log(2n)), Gamma has ring rank 2s+1=O(log n).
The released canonical-filtration procedure on this acquired lattice
has quasipolynomial cost in n and a fixed polynomial dependence on
the original written bit length beta, under the already recorded
[source scope](../../PUBLISHED_BOUNDARY.md). All ideal arithmetic,
ordinary generators, Gram entries and coordinate changes remain
part of this price. The tensor-semistability theorem is used to
prove (9); there is no source call on S^tensor d or a need to write
its j^d ordered tensor coordinates.

The output subspace and equation also admit direct exact validation.
Choose a written K-basis of S_K, substitute it into (2), and expand
the resulting degree-d polynomial in j scalar variables. It has at
most

    B_(j,d)=binomial(j+d-1,d)
        <= binomial(3s+1,s+1) <= 2^(3s+1)                 (14)

coefficients, because j<=2s+1. A division-free determinant circuit
or ordinary coefficient arithmetic computes them with polynomial
work in n,s,B_(j,d) and the written coordinates. Their heights are
polynomial in the numerical degree and written input, with an
absolute exponent on beta. Checking that every coefficient is zero
certifies D|S=0 directly. Thus a claimed vanishing equation need not
be accepted on an asymptotic estimate or an unchecked canonical-source
assertion. This check alone does not prove that the supplied subspace
is canonical or give any minimum-coverage assertion.

The lcm (8) can be acquired by its at most B_(j,d) compositions; its
bit length is at most that of d!. Equation (10), all field and ideal
operations, and the coefficient check therefore retain QP(n)*beta^C
cost for an absolute C when s=O(log n). A larger numerical s is
charged through (14) and the source rank; no binary-degree shortcut
is asserted.

For any nonzero T in a validated vanishing subspace, the middle
catalecticant is singular. Hence the binary polynomial associated
to T has a nonzero apolar annihilator of differential degree at
most s. Its minimum-degree generator is unique up to scalar, since
twice that degree is at most 2s+1. Exact kernel computation and
factorization over K are the existing
[Hessian/apolar readout](HESSIAN_AND_APOLAR_TENSOR_READOUT.md).
Each K-linear factor gives a literal candidate original K-line;
its saturation and profile-six realization are polynomially priced
there and are verified in the original lattice and metric.

Nothing in (9) forces the first canonical rank to satisfy (13).
Nor does D|S=0 force an apolar generator to split over K, or ensure
that any recovered factor is an original minimum direction. The
hidden-jet theorem requires its additional common-site hypothesis.
Consequently this note supplies an acquired vanishing test and a
conditional recurrence construction, not a global minimum cover.
Failure of the inequality or of its line candidates is not a
negative exact-SVP certificate.

The canonical-submodule evaluation method already appears in
[binary-form descent](../../BINARY_FORM_DESCENT.md) and
[semistable frame splitting](../../SEMISTABLE_FRAME_SPLITTING.md).
The new calculation here is its middle-catalecticant specialization
with the weighted Frobenius bound, the local polarization denominator,
the exact rational criterion, and the resulting restricted-rank range.
It does not replace the missing minimum-coverage argument.

## Review

The root, proof auditor, Socratic peer and as-of auditor completed
full saved-text review and returned PASS, including nonfree target-line
accounting, the polarization multiplier, the exact rational gate,
the fixed-bit acquisition cost and the coverage qualifications.
All tensor products in the proof are explicitly balanced over R.
Only this new analytic note was edited. No mathematical
execution, source call, experiment or historical replay was performed.
