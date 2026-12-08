# Independent review of norm-pair selection by an integer hull

The selection theorem is valid for the **real norm relaxation**. It removes
numeric-modulus scanning from that relaxation. It does not optimize separately
rounded track energies, establish norm realization, or lift a norm pair to
the original graph. This review contains no new benchmark execution.

## The finite polygon and its vertices

Let `Q>=1`, reduce the integer `c` modulo `Q`, and let `m>=1` be an integer.
Consider positive integer pairs satisfying `B=cA modQ`, with objective

    f(A,B)=A^(1/m)+B^(1/m).

Replacing either coordinate larger than `Q` by that coordinate minus `Q`
preserves the congruence, positivity and decreases the objective. Hence an
optimum occurs in `[1,Q]²`. The basic feasible set is nonempty, since
`(Q,Q)` belongs to it. No coprimality assumption on `c,Q` is needed.

Put `B=cA+Qz`. The feasible pairs correspond exactly to the integer points
of the rational polygon

    1<=A<=Q,  1<=cA+Qz<=Q.

Its four inequalities have `O(log(Q+1))` coefficient bits. The objective
is concave on this polygon. If an integer-hull point is a convex combination
of hull vertices, concavity bounds its objective below by the weighted mean
of the vertex objectives, and hence by their minimum. Therefore at least
one hull vertex minimizes the objective over all feasible integer points.
This also covers `m=1`, when the objective is linear. It does not claim that
every minimizer is a vertex or that all ties can be listed in small space.

Harvey's two-dimensional integer-hull algorithm supplies the polynomial-time
construction and an `O(s log Amax)` facet bound, with `s` input inequalities.
Here `s=4` and `Amax=O(Q+1)`, yielding `O(log(Q+1))` vertices for the bounded
full-dimensional hull. Segment and point hulls are handled separately. In
particular `Q=1` and nonunit `c` must not be rejected merely because the
integer hull is lower dimensional. Arithmetic must retain its bit costs;
the theorem should not identify an arithmetic-operation count with the
same number of bit operations. [Primary paper, SIAM J. Comput. 28 (1999),
2285–2299](https://epubs.siam.org/doi/10.1137/S009753979528977X)
([accessible PDF](https://www.math.ucdavis.edu/~deloera/MISC/LA-BIBLIO/trunk/Harvey.pdf)).

## Exact comparison of root sums

For positive integer `A,B`, form

    F_(A,B)(t)=Res_X(X^m-A,(t-X)^m-B).

Its degree is at most `m²`, and its integer coefficient height is polynomial
in `m` and `log Q` for the basic polygon. Its roots are sums of an `m`th
root of `A` and an `m`th root of `B`. The desired positive-root sum is its
largest real root: the real part of each summand is at most the positive
root, with equality only for that root. Exact real-root isolation and
polynomial gcd tests therefore compare any two such values, including
equality, in polynomial bit time. The ring degree is explicitly written,
so `m=n/2` is a polynomial parameter, not an exponentially encoded degree.

Floating evaluation without a separation or equality procedure would not
justify an exact minimum. The resultant construction supplies one such
procedure; it need not be the fastest implementation.

## Meaning for the lattice and rounding

For integral tracks in the power-of-two cyclotomic ring, put
`A=Norm_K(x)`, `B=Norm_K(y)` and `c=Norm_K(H)`. When both tracks are nonzero,
these are positive integers and the graph equation gives `B=cA modQ`.
AM–GM gives

    q(x)+q(y)>=A^(1/m)+B^(1/m),  m=n/2.

The selected minimum is consequently a valid real lower bound for those
vectors. One may round this minimum upward to the final integral energy
grid, or to a proved finer affine energy progression. However
`ceil(A^(1/m))+ceil(B^(1/m))` is not concave; evaluating that different
objective only at integer-hull vertices is not justified by this proof.
Rounding each track at a selected real minimizer could overestimate the
minimum of the separately rounded relaxation. Use final-energy rounding
unless an additional argument prices the stronger objective.

Zero-track vectors lie outside the positive-pair polygon. If `H` is a unit
modulo `Q`, both pure-axis minima are `Q²`, and that bound is combined with
the positive-pair bound. Without this unit hypothesis the first-track axis
requires its own valid treatment; the positive-pair result alone is not a
global SVP lower bound. Nor does a selected positive pair certify that the
two norms or their graph relation can be realized by a word.

The frozen Gaussian example `H=1+4i,Q=16` records a concrete retained gap.
Here `c=17=1 mod16`, so `(A,B)=(1,1)` is feasible and gives real norm bound2.
Its actual minimum is18. The stronger physical-energy congruence modulo32
already improves its two-energy relaxation to4; correlations and Gaussian
divisibility are needed in the acquired proof.
[Exact certificate and independent reference](gaussian-energy-certificates/README.md).

## Optional exact valuation strata

The proposed refinement is also valid. For nonzero integral `x`, write
`Norm_K(x)=2^k u` with `u` odd. Every odd prime ideal has norm `p^f` with
`p^f=1 mod2n`, since its residue degree is the order of `p` modulo `2n`.
The unique ramified prime over two has norm two. Factoring the principal
ideal for the proof therefore shows `u=1 mod2n`; the algorithm need not
factor the input to impose this necessary condition.

At a written energy cap `E`, let `M=floor(E^m)`, computed exactly. When
`M>=1`, it suffices to consider `0<=k,l<=bitlength(M)-1`, imposing

    A=2^k mod(2n*2^k),
    B=2^l mod(2n*2^l),
    B=cA modQ.

These are affine integer congruences. Exact integer linear algebra produces
an affine full-rank lattice in two variables, or proves it empty. Intersect
with `[1,M]²`, transform to lattice coordinates, and apply the same integer
hull and concavity argument. The number of strata and all written
coefficients are polynomial in `n,log Q,log(E+1)`. The hull size now depends
on these parameters, not merely `log Q`.

Reduction by `Q` alone need not preserve a stratum; the basic `[1,Q]²`
reduction must not be silently reused here. Empty hulls and exact comparison
to `E` give a decision for the strengthened real norm relaxation at that
cap. The same norm-realization and graph-lifting limitations remain.
In particular `(A,B)=(1,1)` also passes these strata in the frozen minimum18
Gaussian example.

## Stronger acquired congruence modulo nQ

For dyadic `n>=2` and even `Q`, the proof auditor supplied a stronger
universal congruence, independently checked here:

    Norm(v+Qw)=Norm(v) mod(nQ),  v,w∈R_n.

Write the integral polynomial `F(t)=Norm(v+tw)=sum_j a_j t^j`.
Jacobi's determinant derivative is

    F'(t)=Tr(adj(M_(v+tw))*M_w).

Cayley–Hamilton expresses the adjugate as an integral polynomial in the
multiplication matrix. Its product with `M_w` is therefore multiplication
by an element of `R_n[t]`. In the power basis the trace of multiplication
by `z` is exactly `n` times the constant coefficient of `z`. Consequently
`n` divides every `j*a_j`. This is a polynomial identity; no inverse or
nonvanishing hypothesis on `v` is needed.

For each `j>=1`, `2^v2(j)` divides `Q^(j-1)` because `Q` is even and
`v2(j)<=j-1`. As `n` is a power of two, the divisibility `n|j*a_j` implies
`n|a_j Q^(j-1)`. Thus every term `a_j Q^j` is divisible by `nQ`, proving
the congruence. The argument is coefficientwise and does not use ideal
factorization or a principality hypothesis.

Apply it with `v=Hx`. Norm multiplicativity gives the stronger graph-pair
constraint `B=Norm(H)A mod(nQ)`. The norm of the row itself is unchanged
modulo `nQ` when its coefficient representative is changed by `Q`.
The same hull construction applies with modulus `nQ`, producing
`O(log(nQ))` basic hull vertices and retaining polynomial bit complexity.
The optional affine valuation strata use this stronger modulus as well.

For the frozen Gaussian input, the strengthened relaxation has minimum
four, attained by the abstract pair `(2,2)`. That pair also satisfies the
odd-part norm strata, while the actual lattice minimum remains18. Thus the
new congruence strengthens the acquired relaxation but still requires
information beyond the two norms for this explicit input.
