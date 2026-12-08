# Bounded original balls, auxiliary phase corrections, and power invariance

Author, root, Socratic peer and results auditor completed full saved
working-proof and final repository-copy reviews through (9) and Section 6:
all PASS. The mathematical body is frozen.
No mathematical program, experiment, verifier, build or replay was run.
Existing published sources remain unchanged.

The positive statement is a reduction from bounded-energy search in an
arbitrary integral unary metric to acquiring one bounded correction in a
coefficient-metric selfdual unary ideal. It does not acquire that correction.
Repeated phase-quotient formation leaves the recognized subfield degree
unchanged; it is not a descending parameter for this reduction.

## 1. An original word supplies an existential short correction

Let n>=2 be dyadic, K=Q(zeta_(2n)), R=O_K, and av=Tr_(K/Q)/n. Write the
original integral positive unary lattice as (I,alpha), with alpha in K^+
totally positive and

    P=alpha I bar(I) subset R,    q(x)=av(alpha x bar(x)).       (1)

The original module need not be free or selfdual. Its phase quotient

    D=bar(I)/I,       D bar(D)=R

has the integral selfdual coefficient metric q_D(t)=av(t bar(t)). All these
ideals and Gram matrices are acquired by polynomial written-bit arithmetic.
For an original nonzero x, put h=alpha x bar(x) and C_x=(x)I^(-1). Then

    t_x=alpha bar(x)^2 in P D subset D,
    |tau(t_x)|=tau(h),
    A_K(t_x):=av |t_x|=q(x),
    q_D(t_x)=av(h^2),
    (h)=P C_x bar(C_x),
    (t_x)D^(-1)=P bar(C_x)^2.                               (2)

The inclusions follow from alpha bar(I)^2=P D. The last identity follows
by expanding bar(C_x)^2=(bar(x))^2 bar(I)^(-2). It records exactly the
known P factor and the doubled cofactor exponents. It is an algebraic
identity, not a lower bound on the complexity of acquiring either cofactor.

In particular a positive original query through B always has a correction
of mean absolute value at most B, even if the measured phase-descent degree
is n. The [published phase-quotient theorem](PHASE_QUOTIENT_SMALL_SUBFIELD_SUPPLIER.md)
already acquires a correction on its recognized small-degree family. The
existence in (2) holds without that gate.

## 2. Compute the required moments without an unspecified constant

Take an integer numerical cap B>=1. The existing
[Fourier-prefix bank](../../FOURIER_SQUARE_RECOVERY.md)
lists every integral h with A_K(h)<=B in
2^{O((1+B^2)log^2(2n))} polynomial written-bit work. Retain the totally
positive h with av(h)<=B, obtaining the complete finite bank H_B. Exact
positivity is checked by the positive-definiteness of its multiplication
Gram. The bank concerns all such profiles, not only those represented by I.

For h=sum a_j zeta^j define the explicitly computed integers

    T_B=max_{h in H_B} av(h^2)=max sum_j a_j^2,
    L_B=max_{h in H_B} sum_j |a_j|.                         (3)

The bank is nonempty since 1 belongs to it. The power basis is orthonormal
for the coefficient trace metric and h is real, proving the equality in
T_B. Every coefficient satisfies |a_j|<=av(h)<=B, so T_B<=B L_B. Every
conjugate of h is at most L_B.

The prior [Cohen profile argument](COHEN_SPARSE_POSITIVE_PROFILES.md)
gives

    L_B <= exp(O(B^4 log^8(2B))),    T_B <= B L_B.           (4)

Thus both are bounded independently of n for each fixed B. The algorithm
uses the exact maxima (3), not an uncalibrated constant in (4). The primary
input is [Sanders, Theorems 1.1 and 10.1](https://arxiv.org/pdf/1610.07092):
projecting the integer-valued Fourier function onto its anti-periodic part
kills every nonsingleton dyadic subgroup coset. This coefficient bound is
prior work, not a new profile-acquisition theorem.

## 3. One acquired correction completes the original ball

For any acquired nonzero t in D, every original x through B gives

    U=t alpha x^2 in t alpha I^2 subset P subset R,
    A_K(U)=av(|t| h_x)
       <= sqrt(q_D(t) T_B),
    A_K(U) <= L_B A_K(t).                                  (5)

The first bound is Cauchy--Schwarz; the second uses the pointwise bound
h_x<=L_B. A bound A_K(t)<=C alone does NOT give B C without that pointwise
bound or some other joint-profile estimate.

If q_D(t)<=C is certified, run the Fourier bank at any integer at least
sqrt(C T_B), and for every retained U solve

    X^2=U/(t alpha)

in K. Retain every nonzero root in the ORIGINAL ideal I with ORIGINAL
energy at most B. This is the complete original ball. There are at most
two roots per U. Alternatively a certified A_K(t)<=C permits Fourier
budget ceil(L_B C). Every failed prefix, root and membership test is
charged. This is precisely the existing nonunit-multiplier square readout,
with an explicit bound supplied by (3)--(5).

The squared-norm test is exact rational arithmetic. For a proposal with an
asserted mean-absolute bound C, polynomial-bit approximation of the n
complex embeddings computes A_K(t) to additive error at most 1/4. Accepting
only a certified upper bound at most C+1 and using budget ceil(L_B(C+1))
retains every proposal with A_K(t)<=C. Thus exact equality tests between
sums of algebraic square roots are unnecessary; output and approximation
bits remain part of the proposal cost.

Consequently, a positive-only operation which, on every auxiliary (D,q_D)
having a nonzero word through T_B, returns a verified nonzero t through
T_B with probability at least 2/3 and uniform bounded runtime on ALL
inputs would solve the original positive B-query and, on success, list
its full ball. Equation (2) proves the auxiliary promise on original
positive inputs. Its additional work is

    2^{O((1+B^2+T_B^2)log^2(2n))} poly(original bits).      (6)

More generally a supplier returning q_D(t)<=C gives exponent proportional
to 1+B^2+C T_B. A proposal distribution assigning inverse-quasipolynomial
mass to one verified correction within the chosen budget is enough,
after charged repetitions. No emptiness certificate is required. Invalid
outputs are rejected in the acquired D; all original outputs are checked.

The auxiliary lattice is integral selfdual of the SAME degree n. Equation
(6) is a genuine fixed-cap reduction, but not a solution unless the
auxiliary point-acquisition operation is supplied. For variable B, the
dimension-independent bounds (4) need not be polylogarithmic in n.
Writing a fixed-B quasipolynomial bound does not reduce arbitrary binary B
to that regime. Accepted bounded-energy vectors have polynomial coordinate
height in the written Gram and log of their cap, by the inverse-Gram
bound; a hypothetical supplier must also charge all rejected-output bits.

## 4. Repeated phase quotients preserve every descent test

For a unitary coefficient ideal V, V bar(V)=R, define e(V) to be the least
standard dyadic degree e for which, with rho generating Gal(K/K_e), the
ideal V/rho(V) has a generator u satisfying u bar(u)=1. The terminal e=n
always passes. This is the acquired test in the published phase theorem.

For a unitary ideal A, principality is equivalent to having a unitary
generator. Indeed, if A=(a), then a bar(a) is a totally positive real unit,
hence a square epsilon^2 of a real unit in this tower; a/epsilon is the
required generator. More generally this makes the DYADIC Hermitian class
group inject into Cl(R). The full-signature argument and this identification
are already proved in
[dyadic Hermitian class states](../../DYADIC_WITTPIC_CLASS_STATES.md)
and the [mixed-tag phase-collapse proof](MIXED_GALOIS_FULL_TAG_READOUT.md).

For completeness Cl(R) has odd order. Induct up the quadratic tower from
Q(i). Each step has one fully ramified finite prime and no infinite
ramification. The [ambiguous class number formula, Theorem 24.11](https://math.mit.edu/classes/18.785/2021fa/LectureNotes24.pdf)
makes the fixed class number divide the preceding odd class number. If
the new class group had a nonzero 2-primary part, its nonzero 2-torsion
would be a vector space over F_2 with an involution. Such an involution
has a nonzero fixed vector because (rho-1)^2=0. This would make the fixed
class number even, a contradiction. The Hermitian subgroup is therefore
odd as well. This supplies the needed absence of 2-torsion without an
unpriced class-group computation. These statements are specific to the
dyadic maximal order; no oddness assertion is made for general CM orders.

For every integer j>=0 and every tested rho, put A=V/rho(V). Then

    V^((-2)^j)/rho(V^((-2)^j))=A^((-2)^j),
    A^((-2)^j) has a unitary generator
       iff A has a unitary generator,
    e(V^((-2)^j))=e(V).                                    (7)

The middle equivalence follows by applying oddness of Cl(R) to [A] and
then applying the positive-unit normalization just proved. It is also
constructive. A generator
u of A yields u^((-2)^j) for the power, with its actual output bits
charged. In the reverse direction, existence for the power proves that
the ORIGINAL A test must succeed; rerun the deterministic polynomial
prescribed-generator algorithm on A to acquire its unitary generator.
No field root of the supplied power generator is assumed to exist.
[Lenstra--Silverberg, Theorem 1.3](https://arxiv.org/html/1706.07373v3#S1.Thmtheorem3)
is the prescribed-generator routine. In particular the entire pass/fail
vector at all standard subfields can be computed on V itself; explicitly
forming a high ideal power is unnecessary for these tests.

For the actual correction recursion D_0=D and
D_(j+1)=bar(D_j)/D_j, this says D_j=D^((-2)^j) and e(D_j)=e(D).
It does not say that their minima or their best finite-index charts are
equal. Hermitian reduced tensor-power presentations may control written
heights; that representation theorem does not control short-vector energy.

## 5. Exact witness and finite-index accounting under the recursion

Starting from the existential t_0=t_x of (2), set
t_(j+1)=bar(t_j)^2. Then

    t_j in D_j,
    |tau(t_j)|=tau(h_x)^(2^j),
    q_(D_j)(t_j)=av(h_x^(2^(j+1))).                        (8)

These are higher profile moments, not unchanged caps. They can be computed
on the acquired profile bank for any explicitly chosen depth. The crude
bound is B L_B^(2^(j+1)-1). Even the permitted constant profile h_x=B has
the moment B^(2^(j+1)); this illustrates the accounting, not an example
of a hard original input. At fixed B with L_B>1, this bound is polylogarithmic
only while 2^j=O_B(log log n). There is no proved terminal success within
that range. A short arbitrary vector in D_j need not be a 2^j-th field
power, so simply taking roots is not a valid backward transfer.

In a fixed coefficient chart let

    H(V)=[R:R intersect V]=[V:R intersect V].

The two indices agree because V bar(V)=R gives covolume one. Primewise,
H(V) is the norm of the denominator ideal of V. Conjugation exchanges its
positive and negative valuations. Hence, for m a nonzero integer,

    H(V^m)=H(V)^|m|,
    H(D_j)=H(D)^(2^j).                                    (9)

Thus powers do not decrease THIS chart's index. Changing to a new unitary
isometric chart can change H and is a separate operation. The existing
[finite-index orthogonal search](../../COMMENSURABLE_ORTHOGONAL_SVP.md)
and [small-index coefficient-ideal algorithm](../../SMALL_INDEX_IDEAL_SVP.md)
remain useful when their acquired numerical index budgets are small;
neither claims that (2) forces such a chart or that one appears after a
bounded number of class doublings. The prior higher-power section of
[Fourier square recovery](../../FOURIER_SQUARE_RECOVERY.md)
already charges the moments required to use an acquired terminal scalar
correction. The present identities do not replace that charge.

The exact cofactor identity (2) also shows why an allocation cannot simply
be discarded: the special witness retains the original C_x through its
squared conjugate ideal. This is a bijective piece of arithmetic data after
P is fixed, not a complexity lower bound for allocation or for a different
acquisition method.

## 6. Scope and the next positive operation needed

The new bookkeeping consolidates an existential bounded correction, its
precise all-ball completion, and the invariance of the measured descent
test under the proposed class-doubling recursion. Its ingredients are the
existing Fourier/Cohen list, unitary prescribed-generator recognition,
dyadic class facts and finite-index algorithms. No new sampler, useful
finite-index chart theorem, or unrestricted quasipolynomial algorithm is
asserted.

A sufficient next operation is concrete: on every positive original
bounded-cap query, acquire with inverse-quasipolynomial probability one
nonzero t in D with q_D(t)<=C or A_K(t)<=C for a budget making (5) affordable,
using uniformly bounded written cost on every call. The known witness
meets C=T_B in squared norm and C=B in mean absolute value. The preceding
algebra proves neither its acquisition nor a failure of other approaches.
