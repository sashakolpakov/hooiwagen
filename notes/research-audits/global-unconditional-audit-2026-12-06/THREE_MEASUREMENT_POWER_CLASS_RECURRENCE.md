# Three-measurement high-degree recurrence certificates

Status: a proved readout implication and a priced supplied-polynomial gate;
existence or acquisition of a passing menu is unproved. This separate
next-continuation lead changes no frozen artifact or transfer schedule.

## Local relation and global rigidity

Let `n=2^k>=4`, `E=Q(zeta_(2n))`, and `h=n/2>=2`, so `zeta^h=i`.
Let the source `L` have
`O_E`-rank `r`, an original integral scalar isometry `J=zeta`, and an
invariant positive metric. Supply a nonzero `E`-linear covector `beta` and
write

    y_j(x)=Tr_(E/Q(i))(zeta^j beta(x)),
    y_(j+h)(x)=i y_j(x).

For a nonempty finite menu of nonzero Gaussian rationals `a_1,...,a_s`,
consider the three-measurement polynomial

    f(x)=product_(l=1)^s
           (y_0(x)y_2(x)-a_l^h y_1(x)^2).                  (1)

Its physical degree is `2s`. Suppose its exact Gaussian value ideal and
strict whole-ball gate have been acquired and the gate passes at cap `B`.
Every original through-cap word then satisfies `f(J^j x)=0` for every
`j`, since `J` preserves the source and energy. These equations force

    beta(x)=0.                                           (2)

If some `y_j=0`, the local product at `j` is a nonzero scalar times
`y_(j+1)^(2s)`, so all coordinates vanish by forward propagation. Otherwise
put `r_j=y_(j+1)/y_j in Q(i)^*`. Every local equation gives

    r_(j+1)/r_j in (Q(i)^*)^h.

All ratios have the same class modulo `h`-th powers, so their product
over one period is an `h`-th power. But that product is `y_h/y_0=i`.
This is impossible: a Gaussian rational `z` with `z^h=i`, and its inverse,
are algebraic integers, hence `z` is a Gaussian unit; an even power of
such a unit is never `i`. All `y_j` must therefore vanish, and the
nondegenerate trace pairing proves (2).

The factor choices can vary at every position. This proof does not
enumerate their `s^h` patterns. The explicit zero-propagation argument
is essential before introducing ratios.

## Exact arithmetic, gate and readout

For `h>=4` the first three measurements are independent over `Q(i)`:
`beta:E^r->E` is onto, and `1,zeta,zeta^2` are independent in the trace
pairing. For `h=2`, first substitute `y_2=i y_0` and remove dependencies.
Use the actual image and covariance in the
[small-measurement joint tensor processor](SMALL_MEASUREMENT_JOINT_TENSOR_PROCESSOR.md).
For `h>=4` it has six integer coordinates. The complete value ideal of
(1) follows from the lower integer simplex of degree `2s`, using

    binomial(6+2s,6)

actual original-word evaluations. This includes all joint arithmetic
corrections; the product of separate quadratic value ideals is not used.
Alternatively acquire the joint value module of the `s+1` monomials in
`A=y_0 y_2` and `C=y_1^2` first.

The product `product_l(A-a_l^h C)` has only `s+1` terms and can be
expanded by ordinary univariate multiplication. The numerical exponent
`h` and resulting heights are charged; with written menu height `b`,
the expansion has polynomial cost and height in `s,h,b`.

The exact strict gate has at most six real variables and degree at most
`4s`; its covariance and Gaussian ideal are exact. The cited real-algebra
bound costs `(s+1)^O(1)` times a fixed polynomial in written bits.
Equality is refusal. One gate suffices, since translating by `J` preserves
the actual value ideal and isometrically preserves the ambient ball.

On a pass, acquire the original saturated intersection

    L intersect ker_E(beta)

by exact rational kernel/HNF. Its `E`-rank is `r-1` and its ordinary
dimension is `(r-1)n`. Unary input gives exclusion. The original field
and scalar marking remain available. No high-dimensional hypersurface
factorization or exponentially branching recurrence readout is needed.

## The missing selection statement

This proves a high-degree sparse-variable family's rigid readout, not a
passing-menu theorem. The ambient gate requires vanishing on every
point of the actual projected lattice in the projected ellipsoid, even
when its integer source lifts are expensive. A projected lattice point
with nonzero coordinates and `y_0 y_2/y_1^2` outside `(Q(i)^*)^h` blocks
every menu (1). Increasing the menu alone does not remove this obstruction.

A substantive next step must acquire a covector and a passing menu below
the minimum, or enlarge the local arithmetic relation while preserving
a proved cheap readout. Polynomial rigidity alone does not supply that
acquisition. The prior degree preflight allows numerical `s=poly(n)` on
this fixed measurement space, but does not guarantee success.

The initial locus/readout argument has full independent review in
[THREE_MEASUREMENT_RECURRENCE_INDEPENDENT_AUDIT.md](THREE_MEASUREMENT_RECURRENCE_INDEPENDENT_AUDIT.md).
The requested explicit dyadic setup has been added. No candidate value,
norm, interval test, experiment import or run was used.

## Uniform refusal of this menu at large dual minimum

The parent supplied the following stronger challenge, independently checked
by the peer. It limits this particular proposed selector, at every degree.

Assume `h>=8`. Divide the three measurements by a generator `gamma` of
their common Gaussian image ideal `A=Tr(beta(L))`; call the actual image
`Lambda subset Z[i]^3`. This common scaling preserves their ratio and
rescales the value ideal and geometric bound equally. Use the exact
projected metric. Let `mu_star` be the squared original real dual minimum.

At Gaussian `(3)` the residue field is `F_9`. The extension is unramified
with two completed components, each of residue degree `f=h/2>=4`, since
the order of `9` modulo conductor `4h` is `h/2`. Choose a component where
the fractional ideal `beta(L)` has minimum valuation and remove that
valuation. Trace against `1,zeta,zeta^2` surjects onto `F_9^3`: these
elements are independent because the residue degree of `zeta` is at
least four, and the finite-field trace pairing is nondegenerate. Set
the other component to zero and use actual-module local approximation.

Thus `Lambda -> F_9^3` is onto. Both `Lambda/3Lambda` and `F_9^3` have
cardinality `9^3`, so the reduction identifies them. The output residues
`(1,1,2)` therefore specify one affine coset `v+3Lambda`.

The projected dual embeds isometrically in the original dual, as shown
in [the degree preflight](SMALL_MEASUREMENT_DEGREE_PREFLIGHT.md). Hence
`lambda_1(Lambda^*)>=sqrt(mu_star)`. Banaszczyk's covering transference
inequality gives `cover(L)*lambda_1(L^*)<=d/2` in real dimension `d`.
This is Theorem 2.2 of *New bounds in some transference theorems in the
geometry of numbers*, original printed page 632, checked through the
[full-text mirror](https://paperzz.com/doc/7332762/new-bounds-in-some-transference-theorems-in-the-geometry-of)
([publisher DOI](https://doi.org/10.1007/BF01445125)). Apply it to `3Lambda`
in dimension six. Its designated coset contains a point satisfying

    ||y||_projected <= 9/sqrt(mu_star),
    ||y||_projected^2 <= 81/mu_star.                       (3)

The three coordinates are units at `(3)`, and `y_0 y_2/y_1^2` reduces
to `2`. If this ratio were `a^h` for a Gaussian rational `a`, its unit
valuation would force `a` to be a unit at `(3)`. But every element of
`F_9^*` has eighth power one, and `8` divides `h`, so `a^h` would reduce
to `1`. This contradiction allows arbitrary rational menu elements.

Every menu (1), of every finite degree, consequently has a nonzero value
at this actual projected lattice point. The value belongs to its full
Gaussian value ideal. The strict gate therefore refuses whenever

    B*mu_star >= 81.                                     (4)

This is an analytic preflight: it needs no acquired coset representative
or unpriced CVP algorithm. The existing large-minimum unitary families
satisfy (4) at the near-minimum caps under discussion. Thus this particular
menu does not provide their missing uniform escape. The statement is
specific to the power-class relation, not to arbitrary three-measurement
polynomials, other arithmetic recurrences, conditioning, or compact tensors.

The parent and peer independently derived this added refusal section.
The parent completed full saved-text review, including the local
trace surjectivity, quotient-coset identification, covering constant
and rational-menu valuation argument. The independent auditor also
completed full saved-text review, including equality in the constant-81
test, and appended approval to
[THREE_MEASUREMENT_RECURRENCE_INDEPENDENT_AUDIT.md](THREE_MEASUREMENT_RECURRENCE_INDEPENDENT_AUDIT.md).
No numerical work was run.
