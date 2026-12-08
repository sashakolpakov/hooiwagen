# Exact local norm-value spans by sparse carry contraction

This acquires the complete FIRST-residue value span of a written norm
bank. It does not enumerate the residue field, assume that random
evaluations detect every nonzero combination, or expand the full physical
norm polynomials. Small residue fields are included. It is not yet a
higher prime-power saturation algorithm, and no numerical or quantum
implementation is claimed.

This answers a specific acquisition gap in the
[integer-valued polynomial lattice operation](INTEGER_VALUED_POLYNOMIAL_IMAGE_ACQUISITION.md).
The earlier [single-product value-ideal algorithm](MIXED_PRODUCT_VALUE_IDEAL_NORMALIZATION.md)
normalizes one ray. The operation here acquires every linear congruence
among a whole written residue bank. It makes no uniform assertion that
the resulting bank contains a useful short-vector certificate.

## Finite-field statement

Let F_Q subset F_q, q=Q^f, be explicitly presented finite fields. Give P
polynomials f_i in F_q[X_1,...,X_R] of total degree at most k, and optional
scalars gamma_i in F_Q. Define

    v_i(x)=gamma_i*Norm_(F_q/F_Q)(f_i(x)),
    W=span_(F_Q){(v_1(x),...,v_P(x)): x in F_q^R}.           (1)

There is a deterministic exact algorithm acquiring a basis of W and its
annihilator with bit cost

    poly(P,f,R,log Q) * (k+1)^O(R),                        (2)

plus the charged expansion/reading cost of the local polynomials. A
product of k written affine forms can be expanded locally at this cost.
More generally any supplied local arithmetic representation needs an
explicit degree bound and its degree-at-most-k local coefficient array.
No degree-kf physical norm expansion is formed.

The case k=0 is the span of one constant vector. The theorem concerns
the value SPAN, not a list of physical points realizing the computed
row basis. Finite-field acquisition/factorization preceding this input
is separately charged. Once the fields and polynomials are supplied,
the algorithm itself uses only exact finite-field linear algebra.

## First restrict to a nonzero-coordinate stratum

There are 2^R choices for the coordinates set to zero. Restrict each
f_i to that coordinate subspace and require all remaining coordinates
to be nonzero. These disjoint strata cover F_q^R. The final answer is
the sum of their acquired value spans. The zero-dimensional stratum is
one direct evaluation at the origin. It is therefore enough to work on
(F_q^*)^r with 1<=r<=R; below rename r as R.

Write

    f_i(X)=sum_nu a_(i,nu) X^nu,  |nu|<=k.

The physical norm function on this torus is represented by

    V_i(X)=product_(j=0)^(f-1)
       (sum_nu a_(i,nu)^(Q^j) X^(Q^j nu)).                (3)

At layer j, the monomial choice nu contributes exponent digit nu_a
at position j in coordinate a. Each digit is between zero and k.
For nonzero inputs every coordinate exponent is taken modulo q-1.
Use its canonical remainder D_a in {0,...,q-2}; in base Q this excludes
the single all-(Q-1) word in EACH coordinate.

## Unique bounded cyclic carries

Put C=floor(k/(Q-1)). Let d_(j,a) be the canonical output digits. The
reduction of an input exponent sequence nu_(j,a) is represented by

    nu_(j,a)+t_(j-1,a)=d_(j,a)+Q*t_(j,a),
    t_(-1,a)=t_(f-1,a),  0<=t_(j,a)<=C.                  (4)

There is exactly one path satisfying (4) for the canonical output.
Indeed summing against Q^j gives

    E_a-D_a=(q-1)t_(f-1,a),
    E_a=sum_j nu_(j,a) Q^j.

The chosen remainder fixes the nonnegative initial carry, and successive
integer division fixes the entire path. At a largest carry, (4) gives
(Q-1)max t<=max nu<=k, so the bound C holds. Conversely ordinary cyclic
division constructs this path. Excluding the all-maximal output is
essential: otherwise exponents divisible by q-1 have a duplicate
representation. The proof includes f=1 and Q=2.

There are w=(C+1)^R carry states. For an output vector d and incoming
and outgoing states a,b, define the w-by-w matrix

    T_(i,j,d)[a,b]=a_(i,nu)^(Q^j),
    nu=d+Q*b-a,                                         (5)

using zero for a negative component or |nu|>k. Each entry requires only
one local coefficient lookup. A possible output digit has
d_a<=k+C, so one need enumerate only

    d in {0,...,min(Q-1,k+C)}^R.

There are at most (2k+1)^R such labels, independently of the numerical
size of Q. Thus no separate large-Q algorithm is required.

For a complete output sequence, its coefficient in the canonically
reduced polynomial G_i(X), of degree at most q-2 in each variable, is

    trace(T_(i,0,d_0) ... T_(i,f-1,d_(f-1))).             (6)

The trace is the cyclic carry closure. An open transfer would compute
a different polynomial. Formula (4) proves that (6) counts every input
monomial once, with its correct coefficient, including all cancellations
in the finite field. The optional gamma_i multiplies this final trace.

## Acquire all coefficient rows without listing output words

For each seen-mask U subset {1,...,R}, maintain a linear space of tuples
of P matrices over F_q. A prefix belongs to U when precisely those
coordinates have already exhibited an output digit smaller than Q-1.
Initially only U=empty is present, with basis the tuple (I,...,I).

At layer j, for every basis tuple A of each current space and every
output label d, form

    ( A_i T_(i,j,d) )_(i=1)^P

and insert it into the next space indexed by
U union {a:d_a<Q-1}. Compress each space by exact linear algebra.
Its dimension is at most P*w^2. This propagation is exact: multiplication
by a fixed next tuple is linear, so replacing all previous products by
a basis preserves the span of all reachable products. Masks prevent a
linear combination from mixing accepted and forbidden output histories.

After f layers retain only the full seen-mask. Apply the P trace
functionals, with the gamma_i factors, to its basis. The resulting rows
span every coefficient row of the reduced vector polynomial
(gamma_1 G_1,...,gamma_P G_P), and no additional coefficient direction.
There are 2^R spaces and at most (2k+1)^R labels per layer; all matrix
spaces have dimension at most P(k+1)^(2R). This proves the operation
bound in (2), including the zero-coordinate strata.

The interpolation matrix on (F_q^*)^R, using exponents 0,...,q-2 in
each coordinate, is a tensor product of invertible Vandermonde matrices.
Therefore coefficient-row span over F_q equals evaluation-row span
over F_q. This is a proof of span equality; the huge interpolation
matrix is not constructed.

All actual values v_i(x) lie in F_Q. Hence that acquired F_q-space is
the scalar extension of the desired F_Q-space. Expand each acquired
row in any fixed F_Q-basis of F_q and take the F_Q-span of its component
rows. These rows give exactly W: each component belongs to W, while
their scalar extension contains the acquired coefficient space. Ordinary
finite-field kernel computation gives every valid linear relation.
No algebraic-number-field rational-point test is needed.

## CRT and coordinatewise-product composition for raw norm columns

Let O_E contain Z[i], and let L be a full O_E-module of rank R. It need
not be free. Fix a Gaussian prime rho, with residue field
F_Q=Z[i]/rho. Suppose the written columns, at this residue layer, have
the form

    P_i(x)=u_i*Norm_(E/Q(i))(f_i(x)),                     (7)

where u_i is rho-integral with unit denominator and each local f_i has
an acquired integral polynomial expression on L. Unit scalar factors
are allowed; a nonunit normalization requiring higher precision is not
silently included. Factor rho*O_E=product_b p_b^(e_b). Local
bases for L/p_b L identify that module with F_(q_b)^R, q_b=Q^(f_b).
The norm reduction is

    P_i(x) mod rho = (u_i mod rho)
       product_b Norm_(F_(q_b)/F_Q)(f_(i,b)(x_b))^(e_b). (8)

The residue norm is an element of F_Q. On this entire field, including
zero, raising to a positive e_b is the same function as raising to

    e'_b=1+((e_b-1) mod (Q-1)).

Apply the finite-field theorem to f_(i,b)^(e'_b), charging local degree
k*e'_b. At an unramified prime e'_b=1. In a dyadic cyclotomic field the
only ramified Gaussian prime is rho=(1+i), whose Q is 2; then e'_b=1
for EVERY positive ramification exponent. Thus the raw first-residue
norm-value function at this prime requires no degree increase either.

Module CRT makes the residues x_b independently assignable, including
for nonfree L. Apply the finite-field theorem at each block to acquire
its value space W_b subset F_Q^P. The global value space is precisely

    span{w_1 odot ... odot w_s : w_b in W_b},             (9)

followed by the diagonal scalar factors u_i, where odot is coordinatewise
multiplication. Bilinearity proves that multiplying row bases suffices:
replace two spaces by the span of their pairwise coordinate products,
compress to dimension at most P, and continue. Every actual tuple occurs
by CRT, while every product of span vectors is a linear combination of
actual tuples. Thus (9) introduces no spurious value relations.

At most P^2 products of length P occur at each join. Prime factorization,
local bases and coefficient reduction are separately charged exact ideal
and finite-field operations. Formula (8) accounts for ramification;
its exponent reduction covers every Gaussian prime in dyadic fields
without increasing k. With polylogarithmic
R, polynomial or quasipolynomial P and numerical k, and polynomial written
field sizes, the acquired first-layer value span has quasipolynomial
cost, with polynomial dependence on coefficient bit heights.

## Individually primitive-normalized product rays

The operation also covers the already normalized sparse product
dictionary. Give

    F_j(x)=product_(l=1)^(k_j) ell_(j,l)(x),  k_j<=k,
    P_j(x)=Norm_(E/Q(i))(F_j(x))/g_j,

where the ell_(j,l) are nonzero E-linear forms on L, and g_j generates
the EXACT Gaussian value ideal of the norm product, acquired by the
[mixed-product theorem](MIXED_PRODUCT_VALUE_IDEAL_NORMALIZATION.md).
We now acquire joint residue values, not just separate ray divisors.

At each p above rho, with residue size q, acquire a local module basis,
a uniformizer pi, and a_(j,l)=v_p(ell_(j,l)(L)). The primitive local
forms pi^(-a_(j,l))*ell_(j,l) have integral coefficients with a unit
among them. Call their product Ftilde_j, and put
delta_j=min_(x in L) v_p(Ftilde_j(x)). This is the extra fixed-divisor
exponent in the cited theorem.

For q>k, delta_j=0: at most k proper residue hyperplanes cannot cover
F_q^R. Apply the finite-field span algorithm to the reduced Ftilde_j.
A minimizing point can be found deterministically on a grid of k+1
distinct field elements per coordinate, costing (k+1)^R trials. A
nonzero polynomial of total degree at most k cannot vanish on that
entire grid.

For q<=k use the COMMON precision T=ceil(k/(q-1)). The earlier local
expectation proof gives delta_j<T for all columns. Enumerate L/p^T L
once for the whole bank and acquire the functions

    r_j(x)=(Ftilde_j(x)/pi^(delta_j)) mod p.

They are determined by these residues because T>=delta_j+1. The value
is zero when the product valuation exceeds delta_j; at equality multiply
the exact leading residues after division. The same table can acquire
all minima and retain a minimizing residue per column. Its size is

    q^(RT) <= exp(O(kR)).

Take residue norms, with the ramification exponent, and acquire the
span of the resulting value vectors over F_Q. The enumeration is shared
across columns; no independence of the forms is assumed.

Write w_(j,p)(x_p) for the normalized local residue norm function,
including ramification. Local norm factorization and the exact
value-ideal exponents imply that a fixed gamma_j in F_Q^* satisfies

    P_j(x) mod rho = gamma_j * product_(p|rho) w_(j,p)(x_p).

This scalar accounts for local uniformizers, row scalings and the
chosen g_j. It is independent of x. If any local valuation exceeds
its minimum both sides are zero; at simultaneous minima both are
nonzero. Acquire gamma_j by CALIBRATION: combine local minimizing
residues by module CRT to get x_j in L, evaluate the original P_j(x_j)
exactly, and divide its nonzero residue by the product of the local
normalized norm residues. One original-word norm evaluation per column
suffices. This is not a short-vector search or a local leading-unit
oracle. CRT representative heights and every arithmetic operation are
charged.

The CRT/Hadamard composition (9), followed by these diagonal scalar
calibrations, gives the EXACT joint residue value span of the primitive
product bank. Local bases, uniformizers and ideal arithmetic have
polynomial written cost. In dyadic fields, all small-q tables and
calibrations together cost exp(O(kR))*poly(P,[E:Q],written bits), hence quasipolynomial for
polylogarithmic k,R with polynomial dependence on coefficient height.
For a general ramified extension the large-q contraction must additionally
charge degree k*e', as in (8); the residue formula itself remains valid.

In a dyadic field every odd E-prime has norm at least 2n+1. For
k<2n+1 the small-q branch occurs only at the dyadic prime; its q=2
table is still explicitly charged. This observation is not needed
for correctness.

This extends the interface to INDIVIDUALLY normalized products with
acquired exact value ideals. It does not assert that a subsequent
divided LINEAR COMBINATION is another such product; arbitrary
multicolumn divisions retain the higher-precision issue below.

### Few distinct factors with large multiplicities

The small-prime table can be sharpened when each column has at most t
distinct linear factors with positive multiplicities s_(j,l). Let
K=max_j sum_l s_(j,l). Use the existing
[weighted distinct-factor catalog](WEIGHTED_DISTINCT_FACTOR_VALUE_NORMALIZATION.md)
to acquire each exact value divisor. Its bounded-depth proof yields a
slightly stronger fact useful here: EVERY minimizing local word has
each primitive factor valuation less than t.

Indeed, at a recursive node the active affine forms still have primitive
linear parts. Their weighted minimum is strictly less than their total
weight W. A residue branch where all active forms vanish has cost at
least W, so no minimizing word can enter that branch. A global minimizer
must minimize each residual subproblem along its path. At least one
active form therefore becomes a unit at every residue decision, and all
forms have disappeared within t decisions. Every valuation is at most
t-1. This statement concerns all minimizers, not just the particular
witness retained by the earlier catalog.

For q<=t enumerate L/p^t L, shared by all columns. If a column has any
primitive factor valuation at least t, its normalized residue is zero:
the word cannot attain that column's weighted minimum. Otherwise all
valuations and their leading residues are determined by the table.
Compare the weighted valuation sum with the acquired minimum; output
zero for a larger sum, and multiply the leading residues to their
written powers at equality. Thus the entire divided product residue
function, not merely its minimum valuation, is acquired exactly at
precision t. Its cost is

    t^O(tR) * poly(P,[E:Q],written bits,log(max s_(j,l))).

For q>t the primitive factors have a simultaneous unit value, hence the
extra divisor is zero. Apply the finite-field norm-span construction to
their powered product, charging total local degree K. Positive residue
exponents may optionally be reduced modulo Q-1 after taking the residue
norm, with exponent representative 1,...,Q-1, so that zero values are
preserved. At q=t the table above is still valid, although homogeneous
hyperplane avoidance already proves that the extra divisor is zero.

The same minimizing-residue calibration and CRT/Hadamard composition
then give joint first-layer spans for individually primitive products
with large multiplicities. In dyadic fields the additional contraction
cost is (K+1)^O(R) times polynomial field work, while the small-prime
valuation table depends on t instead of K. Explicit value divisors,
word evaluations and exact contracted coefficients can have bit length
proportional to numerical K; those costs remain charged. This does not
make arbitrarily large binary-encoded degrees or arbitrary divided
linear combinations free.

## What the acquired congruences certify

The subsequent [unramified digit theorem](TEICHMULLER_DIGIT_VALUE_MODULES.md)
now supplies complete higher-layer value acquisition at every unramified
prime. The distinction below explains what follows from THIS first-layer
operation alone; it remains relevant to the ramified dyadic case and to
representations outside the new norm-bank contraction.

For integral Gaussian-valued columns, an acquired annihilator row
c in F_Q^P means exactly

    sum_i c_i P_i(x)=0 mod rho  for every x in L.          (10)

Choose Gaussian integer lifts of the c_i. Equation (10) justifies adding
the integer-valued column (sum_i c_i P_i)/rho. This is a complete
first-layer congruence operation, not merely primitive normalization of
each separate ray. It can discover cancellations that no individual
column divisor detects. The coefficient-span proof gives exact validity
without relying on a random evaluation finding a rare exceptional word.

It does NOT automatically permit the same calculation on
the newly divided column. To compute its residue one needs the numerator
modulo rho^2, not merely modulo rho; higher iterations similarly require
prime-power information. The preceding product-ray extension handles
its declared individual divisions, but it does not price arbitrary
multicolumn cancellations to all depths.

The raw ramified residue function is covered by (8), including the
degree-preserving simplification at rho=(1+i). Individually normalized
products have the separately priced local tables above. Neither claims
general higher ramified-digit acquisition: the distinction is valuation
depth and representation, not exclusion of the dyadic first layer.

Thus full Int(V) saturation at high physical degree remains a separate
operation. The result here acquires the complete exact residue image of
the declared bank, and its CRT composition, without the previous
expanded-monomial or rare-sample bottleneck at that layer. A successful
global shortest-vector certificate still requires the subsequent metric
and algebraic readout conditions.

## A complete saturation acceptance criterion using only first layers

There is a useful regime where the preceding operation DOES certify the
full integer-valued lattice, without querying divided columns at higher
precision. First-layer queries may use either declared interface above.
First quotient all formal polynomial identities and choose
d Gaussian-rationally independent, Gaussian-integer-valued columns
P_1,...,P_d. An independent subcollection retains the raw norm formulas
when the original bank has them. Put O=Z[i] and

    M=span_O{(P_1(x),...,P_d(x)):x in L} subset O^d.

Acquire any nonsingular d-by-d matrix E whose rows are actual integral
evaluation vectors. Its row module is contained in M, so the index of
M in O^d divides det(E), as Gaussian ideals. For a Gaussian prime rho
dividing det(E), let

    a=v_rho(det(E)),   r=dim_(O/rho) W_rho,

where W_rho is the COMPLETE residue value span acquired above. If the
local Smith exponents of M are a_1,...,a_d>=0, then

    #{j:a_j=0}=r,
    d-r <= sum_j a_j <= a.                               (11)

Consequently either of the following exact tests settles this prime:

* If r=d, all a_j are zero. M is already rho-saturated, regardless of
  the possibly larger valuation of the sampled determinant.
* If a=d-r, every positive a_j is exactly one. Hence M localized at rho
  is the full inverse image of W_rho modulo rho. No unknown deeper
  valuation remains.

In the second case its dual coefficient lattice is obtained by adjoining
the polynomials

    (sum_i c_i P_i)/rho

for Gaussian integer lifts of a basis of the annihilator of W_rho. The
validity follows from (10), and (11) proves completeness, not just
soundness. At primes not dividing det(E), M is already saturated because
the sampled row module has unit determinant there.

Factor det(E), charge every prime factor and every residue-span query,
and require one of these tests at every prime. If they all pass, the
O-module generated by the original coefficient basis and these finitely
many divisions is exactly

    Int(V)={P in span_(Q(i)){P_i}:P(L) subset O}.           (12)

Gaussian/integer normal forms acquire its basis. Equality follows by
localization at every Gaussian prime. Its exact coefficient Gram is
transported by the acquired rational change of basis, as in the earlier
integer-image construction. If a prime fails both tests, report that
this criterion is unresolved. Failure need not mean that a higher
valuation is actually present: the sampled determinant may simply be
nonoptimal. No repeated rho division or product-ray closure is assumed.

For completeness, the evaluation matrix can be acquired without rare
finite-field sampling. Give a known physical total degree bound D_0 for
the columns and a lattice basis identifying L with Z^D. Independently
sample integer coordinates in {0,...,2 max(1,D_0)}. Whenever current rows
have rank less than d, a nonzero rational combination annihilates them;
formal independence makes it a nonzero polynomial of degree at most D_0.
The elementary grid zero bound shows that a fresh evaluation increases
rank with probability greater than one half. Exact evaluation and rank
tests give a Las Vegas procedure with O(d) expected trials. To bound
all work, fix O(d+log(1/epsilon)) trials with a sufficiently large absolute
constant and return INCOMPLETE if rank d is not reached; that outcome
has probability at most epsilon. Every returned E is checked exactly.

Values on this degree-sized grid and det(E) have polynomial written bit
length in the column descriptions, d,D,D_0. Gaussian factorization can
use quantum integer factoring of Norm(det(E)), with verified prime
factors and product; all acquisition/error costs are charged. The
number of prime factors with multiplicity is at most the determinant's
bit length. Thus (2), the exp(O(kR)) normalization-table cost when that
interface is used, the ideal/local reductions, and ordinary exact normal
forms price the entire accepted regime. A cap on the number of
evaluation attempts yields a finite-cost proposal, not an assumption of
a supplied favorable evaluation matrix.

This is a checkable COMPLETE saturation regime, not a theorem that the
test passes for every norm bank, or that the saturated bank acquires a
global minimum certificate. The higher-valuation obstruction remains
precisely at primes failing the criterion (or lacking one of the required
first-layer representations).

For example, the individually primitive columns X and X+rho^2 Y on
Z[i]^2 have evaluation module with Smith factors 1,rho^2. Their residue
rank is one and the exact index valuation is two, so the one-layer test
correctly declines. This illustrates a genuine missing valuation layer,
not a difficult instance: ordinary coefficient saturation already solves
this linear example.

## Independent derivation and review

The parent and peer independently reached finite-carry reductions of the
norm evaluation problem; the parent's direct multivariate formulation
avoids the peer's extra extension-field encoding. The proof auditor
independently checked cyclic carry uniqueness, bounded states, the
coordinate nonmax masks and zero strata, and coefficient/evaluation span
descent. The output-alphabet bound above unifies small and large residue
fields. The parent and proof auditor subsequently reviewed the primitive
product calibration, ramified reduction and Smith-index acceptance
criterion. The proof auditor also checked the all-minimizers
bounded-depth statement and its high-multiplicity residue-function
consequence. The independent derivation is recorded in
[the rank audit](FINITE_FIELD_NORM_VALUE_RANK_AUDIT.md).
No frozen artifact or experiment was changed.
