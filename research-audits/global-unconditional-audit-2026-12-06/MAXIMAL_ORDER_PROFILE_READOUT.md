# Maximal-order allocations with exact original-module readout

The author, root agent, proof auditor and as-of auditor completed full
saved-text review and returned PASS, including the exact phase list
and the phase-quotient membership refinement. No mathematical program,
source call, experiment, verifier, import or build was executed.

This is an exact conductor separation, not a quasipolynomial selector.
It removes enumeration of nonmaximal-order residue/gluing choices once
a maximal-order allocation is fixed. It retains conductor-supported
valuation choices and tests every returned word in the ORIGINAL module.
The resulting complete profile-six postprocessing costs
`exp(O(n/log(n+1))) poly(original written bits)` when `D^324<2^n`,
after acquiring the exact quadratic-order presentation. Its factoring
stage is quantum; prescribed-generator calls and original membership
checks are deterministic. This is not an all-input exact-SVP theorem.

Subsequent [relative-allocation class readout](RELATIVE_ALLOCATION_CLASS_READOUT.md)
and [ramified squareclass readout](RAMIFIED_ALLOCATION_SQUARECLASS_READOUT.md)
avoid this raw list for the central value gamma=3: they give complete
polynomial original-word decision/search on any acquired compatible
quadratic order, with arbitrary conductor and nonprincipal I. The split
case also covers all positive INTEGER component values of trace six.
They preserve the maximal-order completion and ORIGINAL-I filters here.
Under D^324<2^n the general all-value fallback remains subexponential; neither
result supplies uniform exact optimization of the original image.

## 1. Input and direct antecedents

Let n>=4 be dyadic, K=Q(zeta_(2n)), and R=O_K. The acquired exact
interface is a quadratic etale algebra E/K, either a compatible CM field
or K x K, its positive involution dagger, and

    O=E intersect End_R(L),
    I an invertible fractional O-ideal representing ORIGINAL L,
    H(x,y)=Tr_(E/K)(beta x y^dagger),  beta>>0,
    beta I I^dagger=Different(O/R)^(-1).

Write Dfr=Different(O/R), dfr=disc_R(O), and D=N_R(dfr).
The exact original-coordinate inverse and membership basis of I remain
part of the input. No claim is made about acquiring this interface on
every original input.

For a supplied positive value gamma in Dfr^(-1), with gamma^dagger=gamma
and Tr_(E/K)(gamma)=k, put

    w=gamma/beta,  A=(gamma)Dfr.                         (1)

Then A is an integral invertible O-ideal. The earlier actual-order
realization is to find integral invertible J with JJ^dagger=A and test
IJ for a generator of prescribed absolute square w.

Direct priors are the
[actual-order realization menu](TRACE_PROFILE_CODIFFERENT_MENU.md),
which gives (1) and the factoring-free HNF fallback; the
[unary allocation bound](UNARY_PROFILE_ALLOCATION_BOUND.md) and
[correlation route](../../CORRELATION_ROUTE.md), which already give the
odd-residue-size subexponential count over R; and
[native-neighbor readout](../../NATIVE_UNITARY_NEIGHBOR_SEARCH.md), which
uses an enlarged ideal, prescribed generators, all roots of unity and
an original-membership filter. The present composition applies those
operations to the actual quadratic CM order and the new value menu.

## 2. Exact maximal-order separation

Let S be the maximal order of E, componentwise in the split case. Compute

    I_S=IS,  A_S=AS.                                    (2)

Both are actual extended ideals, not replacement physical lattices.
A_S is integral and dagger-stable. Enumerate integral S-ideals B with

    B B^dagger=A_S.                                     (3)

For every such B, form F=I_S B. Its supplied norm identity is

    F F^dagger
      = beta^(-1) Dfr^(-1)S (gamma)Dfr S
      = wS.                                             (4)

The deterministic prescribed-generator theorem of Lenstra--Silverberg
therefore tests whether F=z_0 S with z_0 z_0^dagger=w. This is exactly
Theorem1.3's norm-compatible input; no unrestricted principal-ideal
oracle is used. If it rejects, skip B. If it succeeds, enumerate
representatives epsilon for mu(S)/mu(K), with diagonal mu(K) in the
split case, and test

    z=epsilon z_0 in ORIGINAL I,
    beta z z^dagger=gamma,
    the original coordinate inverse and profile.         (5)

Return any accepted original word. Multiplication by each root in
mu(K) preserves I, since these are R-units, and preserves the value.
Thus membership is constant on each such phase orbit. To list the whole
represented shell, expand every accepted word by mu(K) and remove
duplicates.

Completeness is exact. An original regular word z with the requested
value belongs to I_S and supplies the integral ideal

    B_z=(z) I_S^(-1).

It satisfies (3), and F=(z). If the prescribed-generator call gives z_0,
then z/z_0 is an S-unit with absolute square one. Positivity of dagger
means that all its complex absolute values are one. Kronecker's theorem
therefore makes it a root of unity in each field component. Its coset
representative in (5) gives an original word in the same mu(K)-orbit as
z, and full-shell expansion includes z itself. Conversely every accepted
word is in the original I and has the required original profile.
No assertion that every extended ideal B descends to an invertible
O-ideal is needed.

This proves that the remaining conductor congruences can be enforced by
polynomially many original-membership tests PER maximal-order allocation.
It does not remove the conductor from A_S. One representative per
mu(K)-coset suffices, rather than all individual phase multiples.

## 3. Arithmetic and root-of-unity costs

The maximal order is obtained in polynomial time with integer
factorization. The primary source is
[H. W. Lenstra, Jr., Algorithms in algebraic number theory (1992),
Theorems 4.4--4.6 and 4.9](https://pub.math.leidenuniv.nl/~lenstrahw/PUBLICATIONS/1992a/art.pdf).
Theorems4.4--4.6 reduce maximal-order computation to square-factor
computation; Theorem4.9 gives expected-polynomial prime decomposition
and valuations with the rational primes supplied. Quantum integer
factorization plus these classical routines prices this stage. Product
algebras are handled componentwise. The integer factorization and
randomized finite-field steps, including amplification, are charged.

[Lenstra--Silverberg, Definition 1.1 and Theorem 1.3](https://arxiv.org/html/1706.07373v3)
allow CM orders in product algebras as well as fields. Each call in (4)
is deterministic polynomial time in its written data.

### The exact phase list in a quadratic field

If E is a field, its root-of-unity group has order exactly one of

    2n, 4n, 6n.                                        (5a)

Indeed write 2n=2^a and the order of mu(E) as 2^b m, with m odd.
Since K is contained in E, b>=a. Coprime cyclotomic conductors give

    [Q(zeta_(2^b m)):K]=2^(b-a) phi(m)<=2.

Thus either b=a,m=1; b=a+1,m=1; or b=a,m=3. These are respectively
the original roots, E=K(zeta_(4n)), and E=K(zeta_3). The two extra
cases cannot occur simultaneously, since their compositum has degree
four over K. This argument does not assume E itself is cyclotomic in
the first case.

Test the two exceptional cases by finding roots in E of
`X^2-zeta_(2n)` and `X^2+X+1`. Each is a polynomial-time quadratic
factorization over the written number field. On success the returned
root supplies the extra phases; otherwise use the original 2n roots.
This acquires the exact list, including all exceptional cases.

The two exceptional fields have relative maximal-order discriminants
4R and 3R. The first follows from the next dyadic cyclotomic power
basis. For the second, K and Q(zeta_3) have coprime discriminants, so
their integral tensor product is maximal and the relative discriminant
is that of `X^2+X+1`, namely 3R. Every suborder has a discriminant
divisible by the maximal-order discriminant. Therefore

    D^(k^4)<2^(4n), k>=2
        implies mu(E)=mu(K), of order exactly2n.         (5b)

Indeed that gate gives D^(1/n)<2^(1/4), whereas the exceptional fields
already require D^(1/n)>=4 or >=3. In the split algebra the exact
phase group is mu(K) x mu(K), of size4n^2.

For decision and search the quotient from (5) is smaller still. In the
tiny-discriminant FIELD case it is trivial: test the returned z_0 just
once. If any root-of-unity multiple belongs to I, then z_0 itself does.
In the two exceptional field cases use respectively representatives
`1,eta` or `1,omega,omega^2`, where eta^2=zeta_(2n) and omega^2+omega+1=0.
In the SPLIT case, quotienting by diagonal mu(K) leaves exactly2n
representatives `(1,zeta_(2n)^j)`, 0<=j<2n. Whole-shell listing expands
accepted representatives by mu(K) afterward. These reductions use only
the original R-module structure; they do not enlarge I or require any
additional unit search.

All ideal bases, ideal products and inverses, S-action, dagger action,
and original membership tests use exact rational linear algebra and
integer normal forms. A written initial order, its overorder and all
ideals of bounded norm below have polynomial bit size. The metric w
retains its original written height. No exponent depending on an
enumeration parameter is applied to the original input-bit length.

## 4. The old allocation count in this larger field

An invertible O-ideal is locally principal, so extending it to S does
not change its absolute norm: both local indices are the determinant
of multiplication by the same local generator. Thus

    X=N_S(A_S)=N_O(A)=D N_(E/Q)(gamma)
      =D N_(K/Q)(N_(E/K)(gamma))
      <=D (k^2/4)^n.                                   (6)

The last inequality is pointwise AM--GM on the positive pair gamma,
sigma(gamma), of sum k. It does not require the norm to be integral
before multiplication by D; X is an integer because A_S is integral.

Factor A_S. A dagger-fixed prime of odd exponent gives NO allocations;
otherwise its half-exponent is forced. At a dagger-exchanged pair
P,P^dagger, both target exponents equal e, and (3) has e+1 choices.

At every odd S-prime, reduction of zeta_(2n) has exact order2n:
its n-th power is -1, distinct from1 in odd characteristic. Hence the
residue cardinality q is congruent to1 modulo2n and q>=2n+1.
The pair contributes q^(2e) to X. Consequently

    number of odd allocations
      <=product(e+1)<=2^(sum e)
      <=2^[log_2 X/(2 log_2(2n+1))].                    (7)

There are at most two S-primes over two, because K has one such prime
and E/K has degree two (or two split components). Thus there is at
most one dagger-exchanged dyadic pair. Its choices contribute at most
1+log_2 X; dagger-fixed dyadic primes again have forced exponents.
The full number is therefore at most

    (1+log_2 X) 2^[log_2 X/(2 log_2(2n+1))].            (8)

This is the same residue-size argument as the cited unary prior,
with the possible dyadic pair and the actual-order discriminant kept.
It is not a new prime-distribution theorem. It charges every rejected
prescribed-generator call and all phase-representative membership tests.

## 5. Complete tiny-discriminant profile-six consequence

The new [orientation-free menu](QUADRATIC_NORM_TENSOR_PROFILE_EXCLUSION.md#4b-an-orientation-free-complete-positive-value-menu)
lists the entire positive trace-six codifferent slice whenever

    D^324<2^n.

There are O(n^9) candidate scalar norms and at most two values per
candidate, with fixed polynomial original-bit processing. For every
listed value, (6) gives X<=D 9^n=exp(O(n)). Equations(2)--(8) therefore
give a complete bounded-error quantum decision-and-search procedure
for regular profile-six words in total time

    exp(O(n/log(n+1))) poly(original written bits).      (9)

In the split case, the already priced
[endpoint tests](SPLIT_ENDPOINT_PROFILE_SIX_TEST.md) handle the two
zero-divisor lanes, making (9) complete for constant profile six.
There is no determinant-orientation or freeness assumption in this
postprocessor. Its input is still the acquired exact quadratic-order
presentation. At other fixed k the same result holds for the positive
regular slice under D^(k^4)<2^(4n); an arbitrary-k endpoint solver is
not imported.

This improves the coarse HNF allocation fallback in the stated regime.
It is NOT quasipolynomial and does not establish an all-input exact-SVP
bound. For general dimension-only D=exp(O(n)), (8) still gives a
subexponential per-value step, but the old complete value enumeration
outside the strict regime keeps its separately charged cost.

## 6. What conductor cancellation did and did not achieve

The maximal-order step bypasses separate nonmaximal residue-class
choices. It does not cancel conductor-supported prime exponents using
I. Multiplication by the fixed I_S merely changes the prescribed class
target. Solving an unrestricted class relation would not enforce the
exponent intervals or original membership in (5).

The [allocation-count companion](SPARSE_NORM_ALLOCATION_COUNT_LIMIT.md) has
one constant value gamma=3, norm9, and exp(Omega(n/log n)) distinct
Cartier allocations on actual split orders. Their maximal extensions
remain distinct: each localized-different factor extends nontrivially
at its chosen base prime and trivially at its conjugate. Thus the order
of (8) can occur for raw lists even in the tiny-D regime. The negative
graph has a polynomial exclusion; its positive projective variant has
an obvious planted word. Neither gives a lower bound against a
compressed selector. A QP method must avoid the remaining raw list,
not merely replace actual-order ideals by maximal ones.

The later class processors linked in the opening now perform such a
joint readout for gamma=3, including this count example. They use exact
dyadic class corrections, squared ideals and complete original K-line
shells, rather than an unpriced equality or class-relation oracle. The
raw-list bound above remains valid for the older general-value method.

Final publication saved-text review record: author, root, proof auditor
and as-of auditor all returned PASS. The complete proof, phase
classification, phase-quotient readout, prior credit and final scope
were reviewed. No mathematical execution was performed.
