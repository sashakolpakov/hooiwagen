# Complete scalar-slope norm value modules on nonfree inputs

A local coordinate pair that is a basis at the dyadic prime makes the
complete Gaussian value module of a scalar-slope linear norm bank
acquirable at every prime. If S is the Gaussian span of at most 2e
explicit actual value rows and C' is the existing ideal-weighted
embedding coefficient module, the exact answer is

    V = S + e*C'.

This deterministic construction uses norm evaluations and normal forms,
without large integer factorization or a precision loop. It is polynomial
in field degree, written bank size and original bit height. A prior
evaluation-minor/factorization route is retained below as an alternative,
not a requirement of the main algorithm. Neither construction asserts
geometric capture or automatic line readout for post-norm mixtures.

## Input-derived coordinates and integral columns

Let E=Q(zeta) be dyadic cyclotomic, A=Z[i], e=[E:Q(i)], and
O=O_E. Let L be a full, possibly nonfree O-module of rank at least
two, given by original integer generators and its marked action.
Acquire a pseudo-basis L=direct_sum I_r v_r using the known explicit
maximal order and the previously priced pseudo-HNF interface.

There is one prime P_2 of O above rho=1-i. For r=1,2 acquire a global
element u_r in I_r having the minimum P_2-valuation of I_r. This is
ordinary local ideal arithmetic: reduce a global ideal generating set
after its known valuation and choose a nonzero residue. It requires
neither principality of I_r nor a large residue search. The actual
global words b_r=u_r v_r form a basis of these two summands locally
at P_2. Let x,y be their rational E-coordinate forms. Locally the
pair (x,y) ranges over O_(P_2)^2; globally its image can be fractional
and nonfree. Remaining coordinates do not enter the bank.

Write arbitrary Gaussian-rational slopes t_1,...,t_P and initially
consider N_i=N_(E/Q(i))(x+t_i y). Clear denominators on the ORIGINAL
generators: choose one positive rational integer c with

    c*(x+t_i y)(L) subset O       for every i.

This is obtained from their finite exact coordinate lists, without
expanding physical monomials. Use integral columns

    F_i=N_(E/Q(i))(c*(x+t_i y))=c^e*N_i.              (1)

Record c; transporting any later coefficient vector restores the
original rational bank exactly. Its written and output bit costs are
polynomial. Infinity, if desired, is the extra column c^e*N(y) and
has the evident endpoint coefficient row.

## Exact dependency quotient and actual evaluation minor

Expand formally N(x+T y)=sum_(j=0)^e A_j(x,y)T^j and put

    d_j=e/gcd(e,j),       d_0=d_e=1,       G_j=A_j/d_j.

Different j have disjoint physical bidegrees. The scalar-row matrix

    R_(j,i)=c^e*d_j*t_i^j,       0<=j<=e,             (2)

therefore gives all exact polynomial dependencies. Choose h independent
columns over Q(i), h<=min(P,e+1), and retain the exact expressions
of the other columns. No nonzero polynomial is discarded by a residue
test. All subsequent modules are computed on these h columns and then
transported back if requested.

The [all-precision scalar-slope theorem](SCALAR_SLOPE_ALL_PRECISION_VALUE_MODULES.md)
gives at most 2e explicit integral elements y_k in O whose values
(G_j(1,y_k))_(j=0..e) have a minor invertible at rho. These are
0,1,pi,1+pi and the two shifts pi+pi^k,1+pi+pi^k for 2<=k<e,
with pi=1-zeta and the separately stated e=1,2 endpoints.
Consequently the ACTUAL original words

    b_1+y_k*b_2 in L                                  (3)

give an evaluation matrix of rational rank h for the bank (1).
Evaluate norms exactly and select an h-by-h nonsingular row minor E_0.
It is Gaussian integral because (1) is integer-valued. Let d=det(E_0).
For the full Gaussian value module V on these h columns,

    d*A^h subset rowspan_A(E_0) subset V subset A^h.    (4)

Thus every possible nontrivial local correction lies over a Gaussian
prime dividing d. Values (3), the selected minor and its determinant
are exact verifiable witnesses. Their bit lengths are polynomial in
the field, bank and original input sizes.

## Main algorithm: one global sum, without factoring

Acquire C' by the deterministic ideal-weighted construction in
[global odd norm saturation](GLOBAL_ODD_NORM_VALUE_SATURATION.md).
For the raw local linear forms in (1), multiply their conjugate
coefficient-row modules coordinatewise, compressing by Gaussian HNF
after each embedding block; then extract Gaussian components. Ideal
weights come from the actual input pseudo-basis. Its proof gives

    C subset C',              C_(rho')=C'_(rho')

at every odd Gaussian prime rho', where C is the true physical
coefficient module. The all-precision unramified k=1 theorem gives
V_(rho')=C_(rho') there. No odd prime needs to be enumerated.

At the dyadic prime, localization of the selected pair is the free
source B^2. Scalar slopes are fixed by every relative embedding.
Independent embedding choices of x or y therefore give exactly the
rows

    r_j^0=c^e*(t_1^j,...,t_h^j),    0<=j<=e,

with their exact column-quotient interpretation. The ideal weights
are units locally, so C'_(rho)=sum_j A_(rho)*r_j^0. Faithful component
descent introduces no new row: these r_j^0 already have Gaussian
coefficients. The scalar theorem gives

    V_(rho)=sum_j A_(rho)*d_j*r_j^0.

Since d_j divides e,

    e*C'_(rho) subset V_(rho) subset C'_(rho).           (5a)

Together with odd-prime equality this proves the GLOBAL inclusion
e*C' subset V subset C'. Its depth bound is independent of slope
height; at two its largest possible elementary-divisor exponent is
at most v_rho(e)=2*log_2(e).

Let S be the GLOBAL Gaussian span of the actual rows from (3). The
scalar theorem proves S_(rho)=V_(rho), while S subset V everywhere.
Now set M=S+e*C'. Both summands are contained in V. At two, S already
gives all of V. At every odd prime, e is a unit and e*C' gives all of V.
Equality at all prime localizations gives

    V=S+e*C'.                                         (5b)

Thus evaluate the at most 2e original words, acquire C', concatenate
their Gaussian generators after multiplying those of C' by e, and
compute one Gaussian HNF. Quotient exact dependencies first or work
in their acquired rational row space. Dualize only after the requested
column transports are applied. The result is the full lattice of all
integer-valued Gaussian mixtures of this bank.

The generators e*C' need not individually be presented as single word
values; their membership in V follows from the exact localization
argument. The actual calibration rows are not falsely called a global
generating set by themselves. All C' ideal arithmetic, embedding maps,
Hadamard steps and normal forms are charged. At degree k=1 the arrays
are linear in source rank and each module has at most e*h Gaussian
generators, so the construction has polynomial written-bit cost and
requires no factorization supplier.

## Alternative: evaluation-minor local reconstruction

Factor the positive integer N_(Q(i)/Q)(d), obtain its Gaussian prime
factors, and verify primality and the complete product. A bounded-error
quantum factorization supplier has polynomial bit cost; a classical
supplier may instead be used with its actual cost charged. The theorem
does not assign polynomial classical complexity to unrestricted integer
factorization. A failed or incomplete supplier returns no normalization,
not a false complete module. Repetition budgets all acquisition errors;
accepted prime lists and products are checked exactly.

For a Gaussian prime rho' dividing d, let

    a_(rho')=v_(rho')(d)+1.                            (5)

By (4), the value module modulo rho'^(a_(rho')) determines its entire
localization. Acquisition uses the original full local module, not just
the submodule generated by the two calibration words.

At rho=1-i, the chosen coordinate pair is a local free basis. The
all-precision scalar theorem says that the normalized G_j value rows
span A_(rho)^(e+1). Projecting through (2) gives EXACTLY

    V_(rho)=rowspan_(A_(rho)) R.                       (6)

This handles rational slopes, the known factor c^e and arbitrary
dependencies. In particular it does not iterate a first-residue test
on newly divided columns: the theorem already supplies the full module.

At every odd rho', E/Q(i) is unramified. Acquire the local bases of the
actual source module in its field blocks. In those bases each c*(x+t_i y)
is an integral linear form. The local degree is k=1, while the Gaussian
residue size Q is greater than one. Hence the all-precision Q>k
coefficient/value equality in
[unramified norm modules](UNRAMIFIED_NORM_COEFFICIENT_MODULES.md)
applies to every block. Acquire its coefficient-row module by the
conjugate-factor Hadamard construction and finite-ring module compression;
combine independent source blocks by CRT/Hadamard and descend faithfully.
This yields the exact joint value module modulo (5).

No residue-field enumeration of size Q occurs. Degree-one coefficient
arrays, finite-field decomposition, Frobenius arithmetic and module
normal forms have polynomial cost in e,h,log Q and (5). Known rational
coordinate denominators are cleared or shifted before raw acquisition;
the integral form condition above is checked on the actual local basis.
The common c in (1) makes the norm columns themselves integral.

At primes not dividing d the module is already A_(rho')^h by (4).
Intersect the finitely many acquired congruence conditions with A^h by
Gaussian/integer HNF and Smith arithmetic. This gives the EXACT global
module V, with coefficient lifts. Its Gaussian bilinear dual gives every
integer-valued Gaussian linear mixture of the bank (1). Transport that
dual by the retained column maps and the factor c^e as needed.

One may also state the mathematical equality V=C here, where C is the
true physical Gaussian coefficient module in the original integral
variables. It holds at two by (6) and at every odd prime by the k=1
unramified theorem. Local basis changes are invertible over the relevant
local integer ring, so they preserve the coefficient module. Equality
at all localizations gives global equality. The algorithm above does not
require an unverified procedure to acquire C: it acquires V directly
using actual values and compact local constructions.

## Complexity, certificates and scope

For any later Gaussian-rational coefficient vector a, the exact value
ideal of the POST-NORM mixture sum_i a_i F_i is a*V. Its Gaussian
generator gives full mixture normalization; equivalently V's bilinear
dual parametrizes every integer-valued mixture at once. This is not
merely the separate primitive normalization of individual norm rays.

For a fixed scalar-slope dictionary, every written support of u columns
therefore admits complete arithmetic normalization before the existing
small-dimensional coefficient or powered-mixture search. If the entire
dictionary is large, charge the number of original norm summands in
every dense basis vector: a sparse vector in a new HNF basis is not
automatically sparse in the original norm representation. Running the
operation on each selected raw support keeps that count at most u.
The existing support enumeration and tensor-degree costs remain explicit;
no successful-support guarantee is inferred.

The main formula (5b) uses only the acquired pseudo-basis, ideal-weighted
C', at most 2e actual norm evaluations, Gaussian HNF and dual arithmetic.
These have polynomial dependence on n,P and original written height,
with fixed exponents. For P<=QP(n), the cost is QP(n) times a fixed
polynomial in original bits. No prime-factorization or failure budget
is needed by this deterministic route.

Its output is a Gaussian basis of V and its dual, exact column transports,
actual calibration words, the C' generators and their ideal/embedding
construction. Optional explicit expansion of norm polynomials is
unnecessary. No numerical energy cap or favorable sample is assumed.

If the alternative route is used, the number of relevant primes and
their logarithm sum are bounded by log N(d). Their precision sum and
every local height remain polynomial. The verified factorization supplier
and its failure budget are then additionally charged, and the output
includes the bad-prime list and local module certificates. These optional
costs must not be attached to the deterministic main formula.

For a unary input first restrict to the half field, giving rank two, and
perform this construction there. The bank is then genuinely available
on every nonprincipal ideal with varying invariant metric. Its Gaussian
post-norm mixtures need not be ordinary homogeneous polynomials in the
two lower-field coordinates; finite-line readout still needs the separate
norm-factor, relative-polynomial, or other rigidity conditions. Complete
saturation alone neither forces a useful relation nor provides a uniform
SVP threshold certificate.

This note composes the independently proved local scalar theorem with
the existing global ideal-weighted module and unramified linear-norm
results. The older finite-evaluation-minor saturation method is retained
only as an alternative. No experiment or frozen artifact was changed.
The parent derived the global sum simplification. The independent
proof auditor completed a full-text review of the revised formula:
the chosen dyadic coordinate pair, ideal-weighted C', inclusion
e*C' subset V, actual calibration module S, localization proof of
V=S+e*C', and polynomial written-bit scope all check. In particular,
the actual calibration rows alone are not asserted to generate V at
odd primes. This was a read-only mathematical review, with no numerical
run or frozen-artifact change.
