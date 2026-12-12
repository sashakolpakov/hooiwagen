# Strict-majority projective capture without place-subset search

Alexander Kolpakov — Advent 2026

Research extension, 10 December 2026. This note strengthens the coverage premise of the fixed-rank projective reader. The locations of the accurate centers need not be supplied. It does not construct a minimum-covering center or family from an arbitrary input. No mathematical program, numerical experiment, test, or build was run.

## 1. Actual source and exact rational metric

Use the notation and actual lattice operations of [the fixed-rank projective reader](FIXED_RANK_PROJECTIVE_CENTERS_AND_ORIGINAL_MINIMUM_READOUT.md), published SHA e1f945fb0cfd2d1615dc18223d33d1d63c4d5a03fb78a06fe7c5fb5480f14860. The original marked module L has fixed native rank r over the degree-n dyadic cyclotomic field K. Its first squared canonical slope is s, acquired from the input, and its first squared norm satisfies mu<=rn s. The actual pair module is

    Gamma=span_R{(sigma x,x):x in L} subset sigma L direct-sum L,

with sigma(zeta)=zeta^5 and raw metric G_0=diag(sigma G,G). Every native submodule of Gamma has squared normalized determinant at least s. The geometric mean of the local raw squared energies of a first pair is at most 2mu.

Fix a rational constant 0<eta<=1/2 and set

    K_0=ceil(1/(2eta)),
    delta=(16rn)^(-2),
    a=delta^(K_0+1).                                      (1)

At each complex place let P_nu be the orthogonal projector onto the supplied center line in the local G_0-orthonormal coordinates. Use

    H_nu=delta^K_0 P_nu+delta^(-(K_0+1))(1-P_nu).           (2)

Both eigenvalues are rational and have O(K_0 log(rn)) bits. The local metric is positive, with no determinant-one requirement.

Assume that one original first x has projective sine distance at most a from its center at at least a fraction 1/2+eta of the n/2 complex places. No condition is imposed at the remaining places. These places may depend on x, on the center datum, and on an unknown parameter; they are never enumerated.

## 2. Product retention with arbitrary errors elsewhere

Write theta for the actual fraction of good places, and e_nu for the squared raw energy of the pair at a place. At a good place its local metric ratio is at most

    delta^K_0+delta^(-(K_0+1))a^2
      =delta^K_0(1+delta)<=2delta^K_0.                     (3)

At every other place that ratio is at most delta^(-(K_0+1)). With the geometric mean over complex places, the total ratio is therefore at most

    2^theta delta^((2K_0+1)theta-(K_0+1)).                 (4)

Because theta>=1/2+eta and K_0>=1/(2eta),

    (2K_0+1)theta-(K_0+1)
      >=(2K_0+1)eta-1/2>=1/2+eta>=1/2.

Consequently (4) is at most 2sqrt(delta)=1/(8rn). Multiplying by the raw pair geometric mean gives squared line scale

    rho_H(R(sigma x,x))<=2mu/(8rn)<=s/4.                 (5)

The actual pair can have arbitrary norm imbalance among embeddings. Only its geometric-mean energy is used. Likewise the inaccurate centers can be completely unrelated to the pair.

## 3. Every rank-two-or-higher submodule is expensive

For a native rank-j local complex subspace with j>=2, the determinant of the restriction of (2) relative to G_0 is at least the product of its j smallest eigenvalues:

    delta^(K_0-(K_0+1)(j-1))
      =delta^((2K_0+1)-(K_0+1)j).

After geometric averaging and the native rank-j normalization, every actual rank-j submodule A of Gamma therefore satisfies

    g_H(A)>=s delta^((2K_0+1)/j-(K_0+1))
           >=s delta^(-1/2)=16rn s.                      (6)

The exponent equals -1/2 at j=2 and is smaller for j>2, so the weakest rank separation occurs at j=2. In particular the displayed uniform rank separation is independent of K_0 and hence of the chosen majority margin.

The fixed-rank reader constructs a rational scalar-mark-invariant ordinary metric H' with 3H/4<=H'<=H. Equation (5) survives, while (6) becomes g_H'(A)>=12rn s>s. Choose the same input-computable rational cutoff s/2<=b<=5s/8. The entire canonical prefix through b contains the protected pair, by quotient contraction, and has native rank at most one. It is therefore exactly one native line. Its sigma-graph intersection and the original Gaussian-field section return a true original first. All false center trials have the same certified rejection or verified-word contract as the predecessor.

No favorable-place subset has been guessed or named. Every metric uses the entire supplied center datum, and the proof applies to whichever strict majority happens to be accurate for the retained first.

## 4. A joint parameter family with a majority coverage promise

The common-field construction in [the common-field construction](COMMON_FIELD_WHITENERS_AND_JOINT_PROJECTIVE_CELLS.md), published SHA e68268c69c4ac28243602484e8db7db948f3ea636c78bed5cfecbe7fb85e87f9, applies to the following weaker premise. For some permitted parameter and some original first, the model is within a/16 in the raw projective metric at a fraction at least 1/2+eta of places. It may fail arbitrarily elsewhere.

Use its same input-acquired approximate whitener C. Replace its grid step by

    kappa=a/(128q), where q=2r.

Midpoint-column reconstruction, the two coordinate changes of condition number less than two, and final rational-center approximation then keep the error below a at every originally good place. The other places need no certificate. There are O_r(n/a) grid comparisons, of logarithm

    O_r(K_0 log n).

For k real parameters, expanded degree d and S_0 domain constraints, all coefficients in one written K^+ and all denominator conditions explicit, the same paid sign-prefix traversal has cost

    [2+(S_0+O_r(n/a))(n+d)]^O(k+2) poly(beta).             (7)

All comparisons are still processed jointly across places. No independent product-cell enumeration and no enumeration of the good places occur. All false parameter prefixes and all failed original-word calls are charged.

For fixed eta>0, fixed r, k=O(log n), polynomial d and S_0, and a strict-quasipolynomial chart portfolio, (7) and all canonical calls cost 2^O_(r,eta)(log^2 n) poly(beta). For a nonconstant eta the displayed dependence is retained: the exponent contributed by the cells is O_r((k+2)K_0 log n), rather than silently treating the majority margin as fixed. The center metric itself has polynomial bit length in K_0 and the original data.

## 5. Scope

This is an explicit product-capture rule that tolerates almost one half arbitrary local errors, with a fixed positive margin, and a paid joint-family implementation. It does not show that an input-derived family has this majority coverage. In particular an arbitrary low-parameter Hopf or suspension model is not certified merely by its compact description. The unresolved all-input step remains acquisition of a covered center or family; the current lemma lowers the number of places on which that acquisition must be correct.
