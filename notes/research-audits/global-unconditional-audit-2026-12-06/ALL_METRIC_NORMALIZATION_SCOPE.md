# Arbitrary metrics: exact normalization and the remaining numerical cost

Independent proof audit, 2026-12-06. This note separates unconditional
reductions already in the repository from an extension of the finite-index
dynamic program. None supplies the missing uniform quasipolynomial optimizer.
The input is a written positive integral Gram and its written cyclotomic
marking, not a membership oracle or an unmarked ideal class.

## What the existing reductions actually provide

1. [Same-conductor coefficient reduction](../../COEFFICIENT_REDUCTION.md#3-clear-denominators-and-preserve-the-integer-energy-gap)
   constructs, in deterministic polynomial bit time, an integral coefficient
   submodule of the same ring rank. Every target minimizer decodes to an
   original minimizer, by the integer energy gap. Original ties need not
   survive. The module may be nonfree, and its numerical index and minimum
   are unrestricted. The Lean result proves the abstract integer-gap lifting
   step; it is not a formalization of the entire arithmetic construction.
2. [Exact shell doubling](../../EXACT_COEFFICIENT_SHELL_DOUBLING.md#the-physical-module-and-the-protected-interval)
   preserves the minimum, doubles its full signed shell, and preserves all
   grades through `(2-delta) mu` after one conductor doubling, at unchanged
   ring rank. It applies to rational metrics and nonfree modules. The exact
   fractional target has the same minimum. Clearing a denominator D scales
   squared energies by D^2. The target need not have integral Gram before
   this clearing, and has unrestricted determinant.
3. [Deterministic half-field factorization](../dyadic-single-row/DETERMINISTIC_HALF_FIELD_FACTORS.md#recovering-the-actual-transport)
   computes actual factors and scalar transport for every written ideal,
   retaining a real-field factor in general. In the unimodular unary case
   it does provide a canonical unitary presentation. At higher ring rank
   the entire Hermitian Gram, including cross terms, is transported; the
   coordinate factors are not independent optimization problems. The
   resulting at most `4^r/2` searches still have the original integer
   dimension and an unpriced mixed-tensor optimization.

The shell-doubling proof uses an unconditional expected-polynomial-time
four-square construction, not an unproved rational four-square heuristic.
The real-field recursion and the explicit compression arguments in
[the saturated embedding](../../SATURATED_COEFFICIENT_EMBEDDING.md) control
intermediate coefficient height. Its rational leaf can use the second
algorithm of [Pollack--Trevino, Section 4](https://www.pollack-math.net/finding4squares.pdf).
That algorithm verifies each candidate and has unconditional expected
polynomial bit cost. A finite replay supplying four squares does not itself
implement or time this general construction.

## The invariant that scalar changes cannot remove

For a rank-one input `(I, alpha)` write

    q_alpha(x) = av(alpha x conjugate(x)),
    V = alpha I conjugate(I).

Here alpha is totally positive in the real subfield. Since the coefficient
trace pairing on R is self-dual, integrality of the full marked Gram implies
`V subset R`: all coefficients of every alpha x conjugate(y) are obtained
from pairings with scalar rotations. V is a conjugation-invariant integral
ideal.

A scalar isometric chart change is

    I' = a I,    alpha' = alpha/(a conjugate(a)).

It leaves V exactly unchanged. Consequently an isometry of this kind to a
canonical unitary ideal U requires

    a conjugate(a) = alpha,    U conjugate(U) = V = R.

Thus unimodularity is necessary. It is also sufficient in this dyadic
setting: the existing deterministic factorization constructs a unitary C
in the ordinary class of I. On I/C, the prescribed-generator algorithm
requests absolute square 1/alpha. Feasibility follows because the remaining
totally positive real unit is a square. This recovers the actual isometry,
including arbitrary written height, rather than merely an abstract class.

Allowing one common rational energy scale changes the criterion to
`V = c R`. For an integral input c is a positive integer. This is precisely
the scaled-unimodular case, and division of the actual Gram by c removes
that scale. Repeated norm-prescribed scalar queries do not change V and
therefore cannot make an arbitrary input unitary by this route. This is
an invariant of scalar isometric normalization, not a lower bound on the
number of arbitrary oracle queries or on all possible algorithms.

Even same-conductor exact coefficient flattening without the unitary
requirement can fail: the repository's quartic example `I=R`,
`alpha=3+sqrt(2)` has primitive integral Gram, determinant 49 and minimum
3. At a conjugation-fixed prime over 7, alpha has odd valuation, so it is
not a relative norm. See the final example in
[exact shell doubling](../../EXACT_COEFFICIENT_SHELL_DOUBLING.md#the-physical-module-and-the-protected-interval).

## Exact criterion for an R-stable unimodular overlattice

There is an R-stable overlattice C containing I, in the *same* metric alpha,
with `alpha C conjugate(C)=R` if and only if every conjugation-fixed prime
has even valuation in V.

Proof: such an overlattice yields the integral ideal `J=I/C` and

    J conjugate(J) = V.

Conversely, if the stated parity conditions hold, choose an integral J
with this identity: split the exponent at each conjugate pair between its
two primes, and halve the exponent at each fixed prime. Then `C=I/J`
contains I and is unimodular. The index is

    [C:I] = Norm(J) = sqrt(det G),

because `Norm(V)=det G` in the normalized coefficient trace metric.
The square determinant condition alone is insufficient, as the quartic
example shows. At the dyadic prime the required evenness is automatic:
alpha comes from the real field and the CM extension is ramified there.

With ideal factorization this is an explicit construction; quantum integer
factoring and finite-field ideal arithmetic give polynomial expected bit
cost. After canonicalizing C by the existing prescribed-generator method,
searching I still imposes the J-congruences inside C. The numerical index
`sqrt(det G)` remains in that constrained search. Hence the construction
does not eliminate the optimization cost.

## Finite-index coefficient DP without unimodularity

Here is a useful extension of
[the unitary finite-quadratic-module argument](UNITARY_MULTIPOLE_GATE_AUDIT.md).
Suppose a rational coefficient basis of a full Euclidean lattice
`L subset Q^d` is supplied and its entire Gram is integral. Put

    A = L intersect Z^d,
    a = [L:A],    b = [Z^d:A],
    X = Z^d/A,   Y = L/A.

Both indices and representatives are computable by rational linear algebra
and integer HNF. The intersection formula in this generality is
`A=(L^# + Z^d)^#`; replacing L^# by L would incorrectly assume self-duality.

The pairing `Y x X -> Q/Z`, induced by the ordinary dot product, is
well-defined and injective on Y. Indeed a vector of L annihilating Z^d is
integral, hence belongs to A. Consequently a divides b. For t in Y of
order D, the corresponding pairing character has exactly order D;
the norm character `chi_t(s)=2<x0,s> mod 1` has order
`D/gcd(D,2)`.

Choose a representative y in L of t and subtract an integer vector z0 to
center it coordinatewise: `x0=y-z0=c/D`, with integer c and
`|c_j| <= D/2`. The denominator is exactly D. Also

    k0 = D q(x0)

is integral, since q(y), q(z0) are integral and Dy is integral. A vector
in the denominator coset is `x0+u`, with u integral; it is in L precisely
when

    [u] = [z0] in X.

Its scaled energy is

    D q(x0+u) = k0 + sum_j (D u_j^2 + 2 c_j u_j).

Every coordinate increment is a nonnegative integer. This includes the
possible zero increments when a centered coordinate is exactly 1/2.
For fixed accumulated cost h, the syndrome s must satisfy
`chi_t(s)=h/D mod 1`. Thus each cost has at most
`gcd(D,2) b/D <= 2b/D` possible syndromes, even though the pairing need
not be perfect. There are at most `DB+1` costs in a ball of squared radius
B and `O(1+sqrt(B))` coordinate choices per transition. The exact sparse
cost/syndrome recurrence therefore gives the bound

    O(d a b (B+1) (1+sqrt(B)))

arithmetic operations, with polynomial written-bit overhead. It counts
every vector through B and can retain an exact witness; cap doubling or a
supplied basis incumbent makes it a terminating exact SVP algorithm. This
bound already includes the zero denominator coset, where all b syndromes
may be required. It is a numerical-index bound, not a bit-polynomial bound.

For a canonical rank-one integral coefficient ideal I, integrality says
`I conjugate(I) subset R`, so no denominator pole occurs at the dyadic
prime. Thus a is odd. Multiplication by the scalar root acts freely on
every nonzero class in I/(I intersect R): for every proper scalar power,
`zeta^j-1` has only dyadic prime divisors and is invertible on this odd
quotient. All nonzero orbits have size 2n and constant additive order D.
The same orbit reduction as in the unitary case gives

    O((a b + n b) (B+1) (1+sqrt(B)))

operations, again with polynomial bit overhead. Here `covol(I)=b/a` and
`det G=(b/a)^2`; neither a nor b is necessarily small. The oddness assertion
was proved for rank one, not for arbitrary integral coefficient modules.

In particular, the deterministic same-conductor reduction produces
`L' subset Z^(nr)`, where a=1. This yields a completely general exact
algorithm with cost controlled by `b=[Z^(nr):L']` and its numerical target
cap B. It does not need an unjustified unitary-normalization step. The
exact-shell fractional target instead requires its integrality to be
checked or denominators cleared before using the above recurrence.

[Frozen independent controls](nonunimodular-dp/PROTOCOL.md) compare this
recurrence with complete rational-vector enumeration through squared cap
5 on two nonunimodular lattices. The indices are respectively `(a,b)=(5,10)`
and `(2,4)`. All 82 vectors, 356 intersection residue checks and 172 prefix
character checks agree. Their theta prefixes are `[1,2,0,0,4,4]` and
`[1,6,12,8,8,36]`. In the second case the order-two denominator coset has
four syndromes per allowed cost, so the factor-two allowance is necessary;
keeping both zero-cost half-center moves produces its six norm-one vectors.
See [exact records](../../../code/research-audits/global-unconditional-audit-2026-12-06/nonunimodular-dp/results.json). This validates the new
finite examples and does not assert a uniform complexity improvement.

## What could advance the global result

The current strongest unconditional choices are: use the deterministic
same-conductor search reduction; use the exact one-doubling shell reduction
when multiplicities or grades matter; or use canonical unitary transport
when the original value ideal is R. Each leaves a written coefficient
module or a coupled half-field problem. Height compression reduces written
bit size but does not make the numerical index or target minimum small.

A useful next result must price the finite-index recurrence jointly in its
large quotient, or solve the coupled coefficient search without expanding
that quotient. Membership access alone cannot be substituted for the
written basis and quotient maps: the new
[membership-versus-Gram construction](../dyadic-single-row/MEMBERSHIP_VERSUS_MARKED_GRAM.md)
and its [one-value refinement](../dyadic-single-row/ONE_VALUE_MEMBERSHIP.md)
explicitly separate these representations. Conversely their oracle and
readable-circuit hardness claims are not hardness results for the written
marked-Gram input of the target theorem.
