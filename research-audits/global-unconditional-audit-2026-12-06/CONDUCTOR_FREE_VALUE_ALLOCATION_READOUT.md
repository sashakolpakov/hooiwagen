# Allocation readout with no conductor exponent in the menu size

For a supplied integral positive value of relative trace k, the remaining
unramified split allocation classes have a complete menu bounded by the
VALUE valuations. Conductor exponents do not enter its size. The existing
scalar-ideal and ramified-squareclass processors read each class, and
complete original K-line shells restore the actual order and module.

For fixed k this gives exp(O(n/log n)) readout for any supplied integral
value, with arbitrary actual conductor. The entire rational-INTEGER-
relative-norm slice is acquired and read in 2^{O(k^2)} times a fixed
polynomial in the written input. At k=6 it has O(n) quotient baselines.
The central value gamma=3 has at most THREE baselines, independent of
n, discriminant and conductor. More generally, the central value k/2
has complete 2^{O(k)} fixed-polynomial readout, including odd k.

The author/proof auditor, root, Socratic peer and as-of auditor completed
full saved-text reviews with PASS, including the central arbitrary-k
corollary in section8. The mathematical text is frozen.
No mathematical program, experiment, producer, verifier, import,
build or replay was executed.

## 1. Exact input and the equivalence classes already readable

Let n>=4 be dyadic, K=Q(zeta_(2n)), R=O_K. Let E/K be a compatible
quadratic CM algebra, either a field or K x K, with positive involution
dagger extending conjugation on K. Write sigma for the nontrivial
K-automorphism and S for the maximal order. Retain the ACTUAL order O,
its invertible ideal I, beta>>0 and the exact map to the original
integral Hermitian binary lattice. The conventions are

    beta I I^dagger=Different(O/R)^(-1),
    H(z,z)=Tr_(E/K)(beta z z^dagger),
    q(z)=av_K H(z,z).

Supply an integer k>=2 and a regular, strictly positive, dagger-fixed
element gamma INTEGRAL IN S such that

    Tr_(E/K)(gamma)=k,
    A=(gamma)Different(O/R) is integral,
    A_S=AS,  I_S=IS,  w=gamma/beta.                  (1)

All these conditions are checked. The invertible different and regular
principal factor make A invertible. Failure of actual codifferent
membership rejects. An original word of value gamma has the integral
maximal cofactor

    B_z=(z)I_S^(-1),
    B_z B_z^dagger=A_S.                             (2)

The [relative class processor](RELATIVE_ALLOCATION_CLASS_READOUT.md)
reads allocations modulo extension of EXACT unitary R-ideals C,
where C bar(C)=R. The
[ramified squareclass processor](RAMIFIED_ALLOCATION_SQUARECLASS_READOUT.md#5a-parity-also-processes-the-entire-ramified-allocation-range)
also acquires all exchanged ramified exponent parities simultaneously,
without enumerating their bit strings. Their algebraic constructions
use gamma and w, not the numerical constant six; only their final unary
shell routine was stated there at trace six. Section4 below supplies
that routine at general numerical k.

Those processors acquire actual original K-lines, not only abstract
ideal classes. They use deterministic relative-class quartering, an
exact prescribed-generator test and, for ramified choices, a squared-
ideal test followed by at most two K-square tests per phase. All possible
original words on the lines are listed. Polynomial-time predicates on
their exact cofactors may then impose retained pins. In particular, we
may pin a DIFFERENCE of valuations, leaving their common shift free.

Maximal-order acquisition and factorization retain their charges from
[MAXIMAL_ORDER_PROFILE_READOUT](MAXIMAL_ORDER_PROFILE_READOUT.md).
Acceptance always checks ORIGINAL I and its exact coordinate inverse.

## 2. Split differences remove the conductor exponent

Fix a base prime p where E/K is unramified and split. Work in the
completion, not an incorrectly identified product localization of a
field. With completed base DVR V and uniformizer pi, for some c>=0,

    S_hat=V x V,
    O_hat={(a,b):a-b in pi^c V}.                     (3)

An invertible I is principal there, say I_hat=v O_hat. Write an actual
regular word as z=v(u_1,u_2), and put j_i=v_pi(u_i)>=0. These are its
maximal cofactor exponents. The defining congruence gives

    j_1=j_2  OR  min(j_1,j_2)>=c.                   (4)

Indeed, unequal valuations give a difference of valuation their minimum.
Put g_i=v_(P_i)(gamma)>=0. The maximal different is trivial, while the
extended actual different is pi^c S_hat. Thus target exponents are
e_i=c+g_i, and (2) gives 0<=j_i<=e_i. Consequently

    delta=j_1-j_2 lies in [-g_2,g_1].                (5)

The interval is independent of c, including c=0. Actual membership
proves it; the proposed baselines need not themselves meet membership.

### Exchanged base primes

If p!=bar(p), label the primes over bar(p) by dagger images of P_1,P_2.
For each delta in (5), choose baseline exponents over p

    j_1^0=max(delta,0),  j_2^0=max(-delta,0),

and target complements e_i-j_i^0 at the dagger primes. These give a
valid maximal allocation. Every actual allocation with this delta
differs by a common shift s in both lanes over p and its opposite over
bar(p). The cofactor ratio is

    (p/bar(p))^s S,                                 (6)

the extension of an exact unitary R-ideal. Hence g_1+g_2+1 baselines
cover the block, regardless of conductor height. The final filter pins
delta, NOT both j_i^0: pinning both would discard the common shifts.
Original membership and (2) enforce the actual bounds and congruence.

### Conjugation-fixed base primes

If p=bar(p) and dagger fixes each maximal prime, each allocation is
forced to half the target exponent, or rejects by parity. If dagger
swaps the two primes, dagger reality gives g_1=g_2=g, and (2) gives
j_1+j_2=c+g. Thus

    -g<=delta<=g,  delta congruent to c+g modulo2,
    j_1=(c+g+delta)/2,  j_2=(c+g-delta)/2.            (7)

There are at most g+1 choices. A unitary R-ideal has valuation zero at
a fixed base prime, so no free common shift remains. This also handles
the unique dyadic base prime; (3)--(4) did not assume odd characteristic.

### Inert and ramified primes

At an unramified inert prime the sole maximal prime is P=pS. For
p!=bar(p), EVERY exponent change extends a power of p/bar(p), including
value-dividing primes. At p=bar(p), the exponent is forced to half the
target exponent. Inert primes therefore contribute no quotient menu.

At an exchanged ramified pair, P^2=pS and

    (P/P^dagger)^j
      =(P/P^dagger)^(j mod2)
         ((p/bar(p))^floor(j/2))S.                  (8)

Even parts are scalar extensions. All parity masks are read jointly by
the cited squareclass processor, whose section5a covers every target
exponent, including value-dividing primes. At a fixed ramified base
prime the unique maximal prime is dagger-fixed, so its exponent is
forced. Only the split differences (5) and (7) require an explicit menu.

### Constructive completeness

Enumerate these differences. For each baseline choose the forced
exponents, arbitrary valid inert/scalar baselines and zero parity for
the ramified bits. Apply the class and squareclass processors. List
their complete original K-line profile-k shells, then filter original
membership, value, exact cofactor target and selected differences.
Any additional pins are tested on the completed word.

Every actual word has one listed difference pattern. Its remaining
cofactor ratio is a product of ramified parity factors and a unitary
scalar extension, exactly the family those processors read. Every
accepted output is an original word of the specified value. Failed
baselines and prescribed-generator tests are charged. Ideal arithmetic
constructs the baselines from the factored target; no residue-field
enumeration or conductor-sized integer interval is used.

## 3. Two elementary dyadic prime bounds

For an odd rational prime p, let g_p count R-primes above p. If
f=ord_(2n)(p), then g_p=n/f. We use

    g_p<=p+1<=2p,
    Norm(p_base)>=2n+1 at every odd base prime.      (9)

If f=1 then 2n divides p-1, so g_p=n<=(p-1)/2. Otherwise f=2^j,
j>=1. Put s=max(v_2(p-1),v_2(p+1)); the other valuation is one.
Factoring p^(2^j)-1 gives valuation s+j. Divisibility by 2n implies
n/f<=2^(s-1)<=(p+1)/2, stronger than the first bound. For the second,
zeta_(2n) retains order 2n in every odd residue field: the cyclotomic
roots have distinct reduction since p does not divide 2n. The residue
cardinality is therefore 1 modulo 2n. At two there is one R-prime,
of residue cardinality two and ramification index n.

For every integer v>=2 we also have

    sum_(p|v) p v_p(v)<=v.                          (10)

For a prime power p^a, pa<=p^a. For distinct prime-power factors their
sum is at most their product, using x+y<=xy for integers x,y>=2.
The single-prime case is already covered.

## 4. Complete original unary profile-k shells

Let (J,alpha) be an acquired original unary line with integral Hermitian
pairing, and put A_line=alpha J bar(J), an integral ideal of R. A word
a in J with alpha a bar(a)=k has cofactor Q=(a)J^(-1) satisfying

    Q bar(Q)=T=(k)A_line^(-1).                      (11)

If T is not integral there is no word. Otherwise T divides kR because
A_line is integral. The sole dyadic prime is conjugation-fixed: its
exponent is forced to half the target exponent or rejects by parity.
For odd p|k, every target exponent is at most v_p(k). Counting all g_p
base primes is a harmless overcount of exchanged pairs. Equations(9)--(10)
and a+1<=2^a give

    number of cofactor allocations
      <=product_(odd p|k)(v_p(k)+1)^(g_p)
      <=2^(2 sum_(odd p|k) p v_p(k))
      <=2^(2k).                                    (12)

For each allocation the existing prescribed-generator algorithm tests
QJ with required norm k/alpha. Expand every successful generator by all
2n base roots of unity to obtain the ENTIRE line shell. The exact
interface and its profile-six specialization are documented in
[SPLIT_ENDPOINT_PROFILE_SIX_TEST](SPLIT_ENDPOINT_PROFILE_SIX_TEST.md)
and [the relative line readout](RELATIVE_ALLOCATION_CLASS_READOUT.md).
This is their numerical-k allocation bound, not a new norm solver.

The cost is 2^{O(k)} times a fixed polynomial in n and the written
input. The numerical k and its factorization are charged. The class
and squareclass processors supply only polynomially many phase-line
representatives. On those lines the metric is k a bar(a), so the
profile-k shell is exactly the norm-one scalar shell preserving the
FIXED gamma. The same calculation handles original split endpoint
lines, where the acquired positive alpha may be arbitrary.

## 5. A conductor-independent bound for each integral value

For the integral gamma in (1), put

    u=Norm_(E/K)(gamma) in R intersect K^+,
    B=k^2/4,
    M=Norm_(K/Q)(u)=Norm_(E/Q)(gamma).               (13)

Both conjugates of gamma are positive and sum to k. Every real
embedding of u lies in (0,B], so M is an integer with 1<=M<=B^n.

At an unramified split base prime p put t_p=v_p(u)=g_1+g_2. Its
contribution is at most t_p+1. The fixed-prime bound (7) is also at
most t_p+1. We may overcount by taking this factor at every base prime
dividing u, even counting both members of exchanged pairs. Thus (9)
gives

    product_(odd base p)(t_p+1)
      <=2^(sum_(odd base p)t_p)
      <=2^(log_2 M / log_2(2n+1)).

The unique dyadic prime contributes at most 1+v_p(u)<=1+log_2 M.
A complete quotient menu consequently has size at most

    (1+log_2 M) 2^(log_2 M / log_2(2n+1)).          (14)

No actual discriminant or conductor exponent appears in this bound.
They still contribute to the written input and polynomial arithmetic
cost. The possibly many conductor primes have scalar or ramified
choices processed jointly, not enumerated.

Combining (12)--(14) gives complete decision, search and original-line
shell listing for a supplied integral value at cost

    exp(O(n log k/log(2n)+k))
       poly(n, beta_in, log k),                     (15)

with a fixed polynomial exponent. Here beta_in charges the actual
input, supplied value and coordinate maps. At fixed k this is
exp(O(n/log n)) times a fixed polynomial for ANY actual conductor.
Maximal-order acquisition and factorization retain their bounded-error
quantum polynomial charges. Once verified factorization is supplied,
the stated processors are deterministic. No original-height parameter
is raised to the variable exponent in (15).

This does not acquire all integral gamma of relative trace k. It prices
their realization once supplied, without the earlier small-discriminant
restriction on the maximal-allocation count.

## 6. Acquired rational-integer-norm values at numerical k

Suppose the desired regular word has relative norm u a RATIONAL INTEGER.
The complete scalar range is

    1<=u<=floor(k^2/4),
    gamma^2-k gamma+u=0.                            (16)

For every integer in this range factor the quadratic over E. In a
field there are at most two roots. In a split algebra there may be
four raw component pairs, but actual relative trace and norm retain
at most two, or one at a repeated root. Check dagger reality, strict
positivity, actual codifferent membership and (1). All retained roots
are integral in S because (16) is monic over Z. This is a complete
ACQUIRED value bank, not a supplied-root or allocation promise.

For rational u, odd prime valuations in K equal v_p(u); the unique
dyadic valuation is n v_2(u). Equations(5), (7), (9) and (10) give the
stronger per-value quotient bound

    (n v_2(u)+1)
      product_(odd rational p|u)(v_p(u)+1)^(g_p)
      <=(n log_2 u+1)2^(2u).                       (17)

For u=1 all products are empty and the bound is one. Paired primes
are overcounted harmlessly. No conductor exponent is enumerated,
including at dyadic places or value-dividing primes.

The O(k^2) scalar values, (17), the class and ramified processors and
the unary cost (12) together give

    2^{O(k^2)} poly(n, beta_in, log k).              (18)

The original written-input exponent is FIXED. All failed values,
difference baselines, square tests and original-line tests are charged.
Polynomial-height ideal representatives and reduced powering are those
of the cited processors; target valuations and logarithms of ideal norms
have polynomial written length. No residue-field enumeration is hidden.

For k bounded by any fixed power of log(2n), (18) is quasipolynomial
for the rational-INTEGER-relative-norm slice of the profile-k problem.
It is not polynomial in log k alone: numerical k is essential. Split
words with u=0 are the original endpoint lines and may be included
using section4 at the smaller 2^{O(k)} fixed-polynomial cost. Arbitrary
nonintegral rational norms and general algebraic norms are not acquired
by (16).

## 7. Profile six and the three central baselines

At k=6, (16) has u=1,...,9. The odd factors in (17) are constants,
and the dyadic factor is O(n). Across this finite value bank there are
O(n) quotient baselines. This sharpens the
[rational-norm profile-six readout](RATIONAL_NORM_PROFILE_SIX_READOUT.md),
whose earlier complete count allowed polynomial powers of conductor
height. Its field/tiny-discriminant refinement and split value list
remain valid.

For gamma=3 the bound is sharper. There is no dyadic value valuation.
The rational prime3 has exactly one conjugation-exchanged pair of base
primes in K. If E/K is unramified split there, g_1=g_2=1 and

    delta=-1,0,1.                                  (19)

If it is inert or ramified, the scalar or ramified processor handles
the pair without an explicit quotient choice. At every other split
base prime g_1=g_2=0. Thus the central value gamma=3 needs at most
THREE baselines in any compatible quadratic CM field or split algebra,
independently of n, actual discriminant and conductor. This improves
the earlier central-value theorem by removing exceptional conductor-
exponent intervals.

An accepted profile-six word has energy six. It is a minimum only
with an independent matching lower bound. Neither (15) nor (18)
acquires the unrestricted algebraic value bank, bounds an arbitrary
numerical minimum by a polylogarithm, or supplies the missing uniform
optimizer for every projected quadratic CM image.

## 8. Central values for every positive integer profile

There is a stronger numerical-k bound for the CENTRAL value gamma=k/2,
for every integer k>=1. This section does NOT assume that gamma is
integral in S. First test the actual codifferent condition, equivalently
that A=(k/2)Different(O/R) is integral. Failure is NO. The maximal
target A_S is then integral, which suffices for the algebraic class
and ramified-squareclass processors and their original-word filters.

At an odd unramified split base prime, put g=v_p(k)>=0. Both value
valuations are g. The proof of (5) gives -g<=delta<=g, and at a fixed
base prime (7) adds its parity condition. Inert changes are scalar
extensions; ramified ranges are already parity-processed. Hence the
odd-prime difference count is at most

    product_(odd rational p|k)(2v_p(k)+1)^(g_p)
       <=2^(4 sum_(odd p|k) p v_p(k))<=2^(4k).       (20)

Use 2a+1<=4^a and (9)--(10); for k=1 the product is empty.

At the unique dyadic base prime normalize v_pi(2)=n. If k is even,
g=n(v_2(k)-1)>=0, so the split fixed-prime possibilities number at
most g+1. If k is odd, g=-n. In the unramified split case integral
target requires e=c-n>=0. Every actual j_i<=e<c, so unequal j_i would
contradict the original congruence (4). Thus j_1=j_2, and the dagger
condition forces both to e/2, whether dagger fixes or swaps the lanes.
Odd e rejects. There is NO dyadic difference choice in this case.
Inert or ramified dyadic extensions have one maximal prime, also with
forced half exponent. This handles the nonintegrality of k/2 directly.

The dyadic factor is polynomial in n and log(2+k). Apply the same
class/squareclass readout, retaining DIFFERENCE pins rather than the
baseline's common shifts. Its original K-line metric is k a bar(a),
and the complete norm-one scalar shell has the bound (12), also at
k=1 with empty odd support. Consequently central-value decision,
search and complete original-line shell listing have cost

    2^{O(k)} poly(n, beta_in, log(2+k)),              (21)

with fixed original-bit exponent. All failed tests, factorization and
original membership checks are charged as before. Thus polylogarithmic
k gives quasipolynomial central-value readout without a tiny-D gate,
an integral-gamma promise or individual conductor orientations. It is
the central slice, not the whole profile-k problem or a minimum theorem.

## 9. Prior credit and review scope

The scalar-ideal class correction, original K-lines and cofactor
filtering are the relative processor. Ramified parity decoding,
principal-square normalization and field-square tests are the
squareclass processor. Prescribed-generator recognition and unary norm
allocations are existing algorithms. The additional operation here is
the local difference interval (5), including (7), combined with the
numerical-k unary count. It removes conductor size from the NUMBER
of remaining quotient classes while retaining the actual input.

The rational-integer-norm slice follows by acquiring its complete bank
and applying these bounds. This is a fixed-original-bit composition,
not an allocation oracle or a claim that all algebraic values have
rational norm.

The author/proof auditor, root, Socratic peer and as-of auditor completed
full saved-text reviews with PASS through (21), including the revised
opening and section8. No mathematical execution was used.
