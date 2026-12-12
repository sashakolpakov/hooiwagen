# Polynomial profile-six readout when the relative norm is a rational integer

The two acquired allocation processors give a complete polynomial test
for profile-six words whose relative norm is a rational integer. The
value bank is acquired from nine scalar norms, and at most nine maximal
prime pairs need explicit allocation. Four irrational split-component
pairs are included. In the small-discriminant field branch, this norm
slice reduces to the already solved central value.

Author, root, proof auditor and as-of auditor completed full saved-text
reviews of this publication copy with PASS. No mathematical program,
experiment, producer, verifier, import, build or replay was executed.

## 1. Input and the complete value bank

Use the exact quadratic-etale setup of
[the relative allocation processor](RELATIVE_ALLOCATION_CLASS_READOUT.md)
and
[the ramified squareclass processor](RAMIFIED_ALLOCATION_SQUARECLASS_READOUT.md).
Thus n>=4 is dyadic, K=Q(zeta_(2n)), R=O_K, E/K is a compatible quadratic
CM algebra, and the ACTUAL O,I,beta and original coordinate map remain.
Consider regular positive dagger-fixed values gamma satisfying

    Tr_(E/K)(gamma)=6,
    u=Norm_(E/K)(gamma) is a RATIONAL INTEGER.          (1)

No claim covers arbitrary rational fractions u. At every embedding,
the two positive conjugates of gamma sum to six, so 0<u<=9. Therefore

    u in {1,...,9},
    gamma^2-6gamma+u=0.                              (2)

For each of these nine integers factor this quadratic over E. A field
has at most two roots. In the split algebra factor componentwise:
there can be four raw pairs, but the relative-trace-six filter retains
at most two when u<9, and only (3,3) at u=9. Check dagger reality,
strict positivity and the actual relative trace and norm. Retained
values are integral in S because the polynomial is monic over Z. Retain
the exact codifferent-membership check in the actual order; it is
necessary for every original value and uses written ideal arithmetic.
This is a complete constant-size ACQUIRED value bank. Split endpoints
(u=0) remain the separately priced endpoint tests.

## 2. Only four rational primes need exceptional allocation choices

For a retained gamma form the maximal target

    A_S=(gamma)Different(O/R)S.

Any prime dividing (gamma) lies over a base prime dividing u, hence
over one of the rational primes2,3,5,7. Outside these primes gamma is
a unit. Every odd actual-discriminant base prime there is outside six.
A conjugation-fixed base prime gives the local NO filter; exchanged
unramified conductor orientations are handled by the relative processor,
and all exchanged ramified ranges by the squareclass processor. There
are no other target primes outside the four-prime exceptional set.

At a dagger-fixed maximal prime the allocation is forced to half the
target exponent, or rejects by parity. The number of dagger-exchanged
maximal pairs above2,3,5,7 is at most

    1+2+2+4=9.                                      (3)

For2, K has one prime and E/K has degree two, so at most two maximal
primes and one exchanged pair. For3 and5, K has exactly two primes
for every n>=4: both residues have order n/2 modulo2n, and conjugation
exchanges the primes. The quadratic algebra has at most four primes,
or two exchanged pairs, for each of these rational primes.

For7, n=4 gives two K-primes. For n>=8 its order modulo2n is n/4,
giving four K-primes. Thus there are always at most four, and at most
eight maximal primes after passing to E, or four exchanged pairs.
This also applies to E=K x K by counting componentwise.

An exchanged pair of target exponent a has a+1 allocations, with
a<=log_2 Norm(A_S). Hence

    (1+log_2 Norm(A_S))^9                            (4)

exceptional baselines suffice. For each choose arbitrary orientations
at the other conductor pairs, apply the combined class/squareclass
processors, and filter the complete original-line word list by its
pinned exceptional valuations. This covers every word in (1) and
charges every failed baseline.

Factorization and presentation retain their charged bounded-error
quantum polynomial cost. Subsequent class corrections, prescribed
generators, square tests, complete original K-line shells and membership
checks have deterministic polynomial written-bit cost. The exponent
nine is constant. No small-discriminant, freeness or principal-lane
premise is used.

Thus the combined method completely decides and searches (1), including
nonprincipal inputs. It does not decide every algebraic norm u in the
real dyadic field, nor make an energy-six word shortest without an
independent lower bound.

## 3. Explicit split values

Among the integers d=9-u for 1<=u<=9, the nonzero K-squares are
1,2,4,8: K contains sqrt(2), whereas sqrt(3), sqrt(5), sqrt(7) would
introduce odd ramification. Consequently the split positive pairs are

    (1,5), (5,1), (2,4), (4,2), (3,3),
    (3+sqrt(2),3-sqrt(2)) and its reversal,
    (3+2sqrt(2),3-2sqrt(2)) and its reversal.          (5)

These four irrational-component pairs are additional to the five
integral rational-component pairs in the relative processor. This is
a complete VALUE list, not an assertion that each input represents
every pair. The preceding algorithm decides actual realization.

## 4. The field case and the tiny-discriminant restriction

Write D=Norm_(K/Q)(disc_R(O)) for the actual order discriminant norm.
In a quadratic FIELD, if d=9-u is a K-square and u<9, each root of (2)
lies in K. Its actual E/K trace is twice that root,
so it fails trace six. A noncentral retained value therefore forces

    E=K(sqrt(3)), K(sqrt(5)), or K(sqrt(7)).          (6)

For u=3, d=6 gives K(sqrt(3)) because sqrt(2) is already in K; u=6
gives the same field. The u=4 and u=2 cases give the other two. For
u=9 the only root is the central gamma=3.

At the corresponding odd rational prime p=3,5,7, the quadratic
extension in (6) is ramified with relative discriminant exponent one
at every K-prime over p. Since K/Q is unramified at p, the quadratic
polynomial has odd valuation there; no dyadic index is needed for
this lower bound. Hence its maximal relative discriminant norm is
at least p^n. The actual order discriminant is a multiple, so D>=3^n.
This excludes every noncentral field value in (1) under the strict
tiny-D gate D^324<2^n. In that regime the norm slice adds the split
sqrt(2) values but no nonsplit value beyond3.

This is a composition of the two cited allocation selectors and elementary
quadratic arithmetic. It neither constructs an unrestricted value bank
nor bounds the remaining nonconstant norm values in the real dyadic field.
The scalar profile-six cap remains distinct from a bound for arbitrary
numerical minima.

The subsequent [conductor-free allocation bound](CONDUCTOR_FREE_VALUE_ALLOCATION_READOUT.md)
sharpens this complete processor: the entire value list above has O(n)
quotient baselines, with at most three for gamma=3, independently of
conductor exponents. It also gives the general rational-integer-norm
profile-k slice in 2^{O(k^2)} fixed-polynomial input cost. The value
classification and original-module filters above are unchanged.

Author, root, proof auditor and as-of auditor completed full saved-text
reviews of this publication copy, including the field refinement, with PASS.
