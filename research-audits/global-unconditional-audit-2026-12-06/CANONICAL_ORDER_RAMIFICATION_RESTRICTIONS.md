# Ramification restrictions from the canonical order discriminant

The acquired quadratic multiplier order has a small relative
discriminant in the completed canonical branches. Combining that
bound with the exact dyadic residue degrees excludes every odd
rational prime below 31 in the square and quartic rank-two
branches, and every odd prime below 127 in the quartic rank-one
branch. These exclusions concern the ACTUAL order: they exclude
both field ramification and a nonmaximal conductor at those primes.

For a nonsplit compatible CM field, a separate local-character
argument supplies a parity constraint on its odd ramified primes.
Neither argument proves that the field splits, that every nonsplit
relative discriminant has root at least two, or that the remaining
unary optimization is quasipolynomial.

Author, root, proof-auditor and results-auditor full saved-text
reviews are complete with PASS, including the dyadic character
argument and its cited conductor and reciprocity formulas.
No mathematical program, experiment, source call or replay was run.

## 1. Actual order and existing canonical bounds

Write

    K=Q(zeta_(2n)),  R=O_K,  F=K^+,
    n=2^(a-1)>=4,   m=[F:Q]=n/2=2^(a-2).

Let E be a quadratic etale K-algebra with a positive involution
dagger extending conjugation on K. Let O be its actual
dagger-stable multiplier order, and put

    dfr=disc_R(O),       D=N_(K/Q)(dfr),       c=D^(1/n).       (1)

The trace definition of the codifferent makes dfr stable under
conjugation. This does not require O to be maximal or globally
free. If E is a field, its maximal-order discriminant divides
dfr. Thus every lower bound for the field discriminant also
bounds D from below, whereas an upper bound for D controls both
the field discriminant and the order conductor.

The existing endpoint determinant calculations give:

| Acquired canonical branch | Exact bound | Root bound |
| --- | --- | --- |
| First square piece of rank two | D^3 <= 2^(2n) | c <= 2^(2/3) |
| First quartic piece of rank two | D^15 <= 96^(2n) | c <= 96^(2/15) |
| First quartic piece of rank one | D^5 <= 3^n | c <= 3^(1/5) |

All three root bounds are strictly below two. These are results
about the completed branches, not assertions that every input
has one of those canonical ranks. See the
[square branch](QUADRATIC_CANONICAL_ENDPOINT_BRANCH.md),
[endpoint different calculation](QUADRATIC_ENDPOINT_DIFFERENT_BOUND.md),
[automatic quartic rank-two vanishing](QUARTIC_RANK_TWO_AUTOMATIC_VANISHING.md)
and [projective determinant twist](DETERMINANT_TWISTED_CANONICAL_REAL_STRUCTURE.md).

The earlier endpoint note already excluded three and classified
the compatible nonsplit extensions unramified outside two. The
new calculation below is the uniform odd-prime refinement of
that argument. It uses neither class number one nor an unproved
version of Weber's conjecture.

## 2. Exact residue degree and the prime-orbit lower bound

For an odd rational prime p define

    s(p)=max(v_2(p-1),v_2(p+1)) >= 2,
    f(p)=2^max(0,a-s(p)).                                  (2)

Then f(p) is the residue degree of p in F. Indeed, the Galois
group of F is (Z/2^a Z)^*/{+1,-1}. Choose the sign epsilon so
that epsilon*p is 1 modulo four. Its difference from one has
2-adic valuation s(p). Successive squaring raises that valuation
by one, so its order modulo 2^a is exactly (2).

At a prime of F above p the extension K/F is unramified of
degree two. There are two possibilities. If it splits, its two
K-primes have norm p^f and conjugation exchanges them. If it is
inert, its single K-prime has norm p^(2f) and is fixed by
conjugation. Since dfr is conjugation-stable, any occurrence of
p in D therefore gives

    p divides D  =>  D >= p^(2 f(p)),
    c >= p^(f(p)/m)
      >= p^(1/2^(s(p)-2)).                                (3)

The final inequality also holds when a <= s(p): then f=1 and
1/m >= 1/2^(s(p)-2). There is no assumption that a whole rational
prime ideal (p) divides dfr. Only the one necessary conjugation
orbit has been charged, so (3) applies equally to sparse support.

For example, the exact integer necessary tests under the three
canonical bounds are respectively

    p^(6f) <= 2^(2n),
    p^(30f) <= 96^(2n),
    p^(10f) <= 3^n.                                       (4)

These avoid approximate logarithmic comparisons.

## 3. Uniform small-prime exclusions

Every odd prime below 31 has s(p)<=4. For s=2 its lower bound
in (3) is at least 3; for s=3 it is at least sqrt(7); and for
s=4 it is at least the fourth root of 17. All exceed two.
Consequently the square and quartic rank-two bounds exclude
every odd p<31. The same exclusion holds a fortiori in the
quartic rank-one branch.

For p<127 there is no prime with s(p)>=6: the only additional
candidates below 127 congruent to +1 or -1 modulo 64 are 63
and 65. With s=5 the smallest prime is 31, giving

    c >= 31^(1/8) > 3^(1/5).

The cases s<=4 already have lower bound above two. Thus the
quartic rank-one bound excludes every odd p<127.

At every excluded p the actual order is maximal and the
quadratic etale algebra is unramified. In the split case this
means that the order conductor is prime to p; it does not
introduce any field-extension assertion.

The cutoff is an exclusion, not an existence theorem for the
next prime. The residue-degree lower bounds for 31 and 127 are
respectively 31^(1/8) and 127^(1/32) once the conductor is large
enough. These numbers fall below the corresponding canonical
root bounds. Whether an actual compatible field with such
sparse support exists requires additional global and dyadic
conditions. Formula (3) alone does not answer that question.

## 4. A dyadic character constraint for the nonsplit field

Now assume E is a field. Its positive involution gives a
totally real quadratic extension E^+/F, and E=K E^+ is
biquadratic over F. The following assertion concerns FIELD
ramification, not extra primes in the conductor of O:

    If D^(1/n)<2, the number of odd F-primes ramified in
    E^+/F whose residue norm is 3 modulo four is even.        (5)

Here primes are counted individually in F. Distinct primes
above the same rational p need not have the same ramification
status in E^+/F.

Let F_2 be the completion at its unique dyadic prime. Its
absolute ramification degree is m, so v_(F_2)(2)=m. The local
quadratic character chi_0 belonging to K/F has conductor
exponent two. For example, the usual discriminants

    |disc(K)|=n^n,       |disc(F)|=n^m/2

give N_(F/Q) disc(K/F)=4; the unique dyadic prime has norm two.

Let chi be the local quadratic character for E^+/F, allowing
the trivial character when the local algebra splits. If
chi(-1)=-1, then -1 belongs to the principal-unit group U_m,
so the conductor exponent b of chi is at least m+1. Since
m>=2, this is strictly larger than the conductor of chi_0.
The product chi*chi_0 has the same conductor exponent b:
chi_0 is already trivial on the last unit group on which chi
is nontrivial.

The biquadratic conductor-discriminant formula now gives
dyadic exponent 2+2b for disc(E/F). The discriminant tower
identity subtracts twice the exponent of disc(K/F), yielding

    v_(F_2)(N_(K/F) disc(E/K)) = 2b-2 >= 2m=n.             (6)

K/F has residue degree one at two, so this is also the
relative discriminant exponent at the K-prime. Its absolute
norm contributes at least 2^n. Since the field discriminant
divides the actual order discriminant, (6) contradicts c<2.
Therefore chi(-1)=1.

Apply the global quadratic character of E^+/F to the principal
idele -1. Every real place contributes one because E^+ is
totally real, and the dyadic factor is one by the preceding
argument. At an unramified odd prime the character is trivial
on units. At a ramified odd prime of residue norm q it restricts
to the quadratic residue character and takes value
(-1)^((q-1)/2) on -1. Their product is one, proving (5).

This uses the standard local conductor-discriminant formula
and global reciprocity; see [Conrad, Theorems 5.8, 7.5 and 7.7](https://kconrad.math.uconn.edu/blurbs/gradnumthy/cfthistory.pdf).
It does not imply that E/K is unramified at two. A smaller
nonzero dyadic discriminant exponent is compatible with c<2.
Nor should (5) be applied to an odd prime present only in the
nonmaximal order conductor.

## 5. Acquisition and the remaining arithmetic scope

The actual order discriminant is already acquired by the
trace-pairing and integer-normal-form operations in the
endpoint construction. For any supplied rational prime p,
(2) and (4) use polynomial work in n and the written bit
length of p. Testing the two finite lists of excluded primes
requires no integer factorization. These are inexpensive
necessary tests on the acquired data, with a fixed polynomial
exponent in the original input height.

The field parity conclusion is structural. This note does not
claim a factorization-free listing of every ramified field
prime, nor use such a listing as a hidden algorithmic input.
The existing exact original-lattice transfer remains valid
throughout; these restrictions do not replace its optimization
step.

Oddness of the real class number and full unit signatures
explain the previously proved unramified-outside-two
classification. More generally, they determine at most one
totally positive squareclass for each prescribed finite
valuation-parity support: two such classes differ by a
square ideal, odd class number makes the quotient ideal
principal, and a totally positive unit is a square. This
uniqueness does not bound the number of supports or give the
needed norm lower bound. In particular, neither (3) nor (5)
proves that every nonsplit compatible E/K has c>=2.

No new minimum-capture or quasipolynomial optimization theorem
is asserted. The contribution is the explicit order-prime
restriction and the additional necessary field-character
parity condition.

Full saved-text review status: author, root, proof auditor and
results auditor complete with PASS. No further mathematical
changes are pending.
