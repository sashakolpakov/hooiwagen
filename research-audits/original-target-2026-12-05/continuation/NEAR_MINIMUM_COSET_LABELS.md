# Near-minimality removes collisions, but not the labels

This records and checks two observations from the collaborating researcher. Let `L` have squared minimum `mu`, invariant dyadic action `J` of order `2n`, and `n>=2`. Put `i=J^(n/2)`. No coordinates or favorable lower-field submodule are supplied.

## Reduction modulo twice the lattice

If `T<2mu`, two nonzero words `x,y` through squared energy `T` in the same class modulo `2L` must satisfy `y=+x` or `y=-x`. Indeed both `(x+y)/2` and `(x-y)/2` belong to `L`. If neither is zero, the parallelogram identity gives

\[
  2\mu\le q((x+y)/2)+q((x-y)/2)=(q(x)+q(y))/2\le T,
\]

a contradiction. The zero class has no nonzero word at this cap. Consequently each occupied class contains exactly one antipodal pair.

The action of `J` on occupied classes has orbit size `n`. If `J^j x` is congruent to `x` modulo `2L`, the preceding uniqueness gives `J^j x=+x` or `-x`. Irreducibility of `X^n+1` implies that this can happen only for `j=0 mod n`. Hence the signed-orbit count through the cap is exactly the number of occupied classes divided by `n`.

This is an exact consequence of the near-minimum promise, but it does not find the occupied classes. In the [free-module population examples](NEAR_FIRST_POPULATION.md), the cap is less than `2mu` and there are `exp(Omega(n/log n))` scalar orbits. Therefore there are also `exp(Omega(n/log n))` occupied mod-`2L` labels, despite a unique shortest scalar orbit. Removing all within-label ambiguity has not reduced their number to quasipolynomial.

## Reduction modulo `1-i`

Give the real space its ordinary complex Hermitian form associated to the orthogonal complex structure `i`. If `x,y` have the same class modulo `(1-i)L`, then all four words

\[
                 (x+i^j y)/(1-i),\qquad j=0,1,2,3,
\]

belong to `L`. Unless `x` and `y` differ by an `i`-phase, none is zero. Since multiplication by `1-i` scales squared norm by two, their energies have mean `(q(x)+q(y))/2`. All four must have energy at least `mu`. It follows that

\[
 |\operatorname{Re}\langle x,y\rangle|,
 |\operatorname{Im}\langle x,y\rangle|
 \le (q(x)+q(y))/2-\mu.
\]

At the exact minimum the distinct complex lines in one label are mutually orthogonal, hence number at most `rn/2`. Through squared factor `1+epsilon`, both readings have magnitude at most `epsilon mu`.

These are statements about the ordinary complex Hermitian form in dimension `rn/2`. A bound on all conjugates of a `K`-valued pairing, or a bound by the ring rank `r`, would require additional arguments. For near-minimal rather than exactly minimal words, the exact orthogonality and its linear cardinality bound no longer follow.

## Consequence for the algorithm

A successful aggregation must compute the parity of occupied label orbits, or extract one minimum-bearing label, without enumerating all occupied labels. Orthogonal closure of a supplied exact-minimum label may organize its representatives, but no procedure to obtain that label has been proved here. The two coset observations strengthen the structural promise; they do not yet price the promised parity oracle.
