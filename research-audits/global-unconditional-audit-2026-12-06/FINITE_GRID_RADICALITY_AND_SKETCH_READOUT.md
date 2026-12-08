# Exact finite-grid algebra and what a linear sketch preserves

This note audits the parent's radicality refinement of the globally acquired
interval certificate, and gives a precise limitation of linear residual
sketches and mixed-radix polynomial readout. It does not rule out compact
tensors, nonlinear aggregation, or a new structured minimum-energy decoder.
No experiment, arithmetic probe, source import or historical run was used.

The construction and numerical-degree bounds are those in
[GLOBAL_INTERVAL_FRAME_INDEPENDENT_AUDIT.md](GLOBAL_INTERVAL_FRAME_INDEPENDENT_AUDIT.md)
and [INTEGER_INTERVAL_SPARSE_TENSOR_CERTIFICATES.md](INTEGER_INTERVAL_SPARSE_TENSOR_CERTIFICATES.md).
The older [PSD-face RANSAC note](RANSAC_PSD_FACE_CONDITIONING.md) already gives
a generic-gradient example where a small equation sketch loses rigidity.
The odd-map statement below applies to EVERY linear sketch of this interval
bank, rather than only generic sketches of that example.

## A split radical ideal with an exact N+1-generator presentation

Use original coordinates `L=Z^N`, a positive rational Gram G, and integer
rows `a_j` generating the full dual. Include N independent rows among them;
write D for the matrix having these rows. Put

    f(T)=product_(k=-m..m)(T-k)/(2m+1)!,   d=2m+1.

Let `r_alpha(x)` denote all chosen residual polynomials, including the
J-translates when required. Every residual is `f(a_j J^k x)`. The first N
independent, untranslated equations define the ideal

    I_D=(f((Dx)_1),...,f((Dx)_N)) subset Q[x_1,...,x_N].

The linear coordinate change `y=Dx` is invertible over Q. Each univariate
factor is square-free and splits over Q, with the d distinct roots
`-m,...,m`. Tensoring the ordinary Chinese remainder decompositions gives

    Q[x]/I_D = product_(k in {-m,...,m}^N) Q.              (1)

The corresponding original coordinate is `x=D^-1 k`; if the independent
vectors are stored as columns, use the corresponding transpose.
There is no complex or nonrational point in this initial grid.

Adjoin all residual equations. An ideal in a finite product of fields is
the product of either zero or the entire field in each coordinate. Therefore

    Q[x]/(I_D,(r_alpha)_alpha) = product_(x in Z) Q,       (2)

where Z is exactly the subset of the rational grid at which every residual
vanishes. This is a radical zero-dimensional ideal, and all its points are
simple. Since all frame measurements at such a point are integers and the
rows generate the full original dual, `Z subset Z^N`. The interval bounds
make Z finite. The cap construction guarantees `Z intersect {q<=B}` is
exactly the original through-cap lattice set, including zero.

There is a constructive presentation using only N+1 equations. Set

    F=sum_alpha r_alpha^2.

At every factor of (1), all residual values are rational real numbers.
Consequently F vanishes at that factor exactly when every residual does.
At every other factor F is nonzero and hence invertible. Thus, over Q,

    (I_D,F) = (I_D,(r_alpha)_alpha).                      (3)

This equality needs neither a Groebner-basis expansion nor grid enumeration
to establish it. The existing sparse circuit supplies F. It does not assert
a small explicit representation of every ideal-membership multiplier.
Although F ALONE can have complex extraneous solutions, retaining the
independent interval equations removes them all.

## Every undersized linear residual sketch introduces near-origin zeros

Let `r:R^N -> R^M` be the full residual vector. It is continuous and odd,
because f has symmetric roots and odd degree. Let `R:R^M -> R^s` be ANY
real linear map with `s<N`, including an input-dependent or random JL map.
For every sufficiently small positive epsilon, the G-sphere

    x^T G x=epsilon^2

is homeomorphic to `S^(N-1)`. The restriction of `R r` to it is odd. Pad the
target by zeros to dimension N-1 and apply Borsuk--Ulam: there is a point
on that sphere with `R r(x)=0`.

The standard odd-map theorem is stated as Corollary 1.3 of Michael Taylor's
[Borsuk's Theorem](https://mtaylor.web.unc.edu/wp-content/uploads/sites/16915/2021/11/borsuk.pdf),
page 1, and in Florian Frick's
[Generalizations of the Borsuk--Ulam theorem](https://www.math.cmu.edu/~ffrick/owr-1908-frick.pdf),
page 1. Both source statements were opened and read for this audit.

Choose epsilon smaller than the first lattice length and than sqrt(B).
The resulting x is nonzero, in the cap, and not a lattice point. The full
residual vector is nonzero there, while `||R r(x)||^2=0`. Thus a linear
residual sketch into fewer than N real coordinates cannot preserve this
finite real zero locus or a positive relative lower norm bound on the
continuous residual image. The conclusion holds for EVERY sketch, not
merely with high probability. It also applies to any continuous odd
compressed residual map with fewer than N outputs.

This statement is deliberately narrow. The even nonlinear scalar F already
preserves the real zero locus and is not an odd-map sketch. A sketch
guaranteed only on a finite supplied list is also outside the statement:
its extra zeros may lie off that list. Restoring every J-translate of a
sketch increases the total scalar output count; the obstruction applies
only if that TOTAL remains below N. Projection followed by integer-fiber
acquisition is not ruled out.

## Mixed-radix compression has small height, but not small polynomial degree

On the initial grid write `b_i=k_i+m` in `{0,...,d-1}` and encode it by

    c(k)=sum_(i=1..N) b_i d^(i-1).                       (4)

This explicitly acquired linear code is injective and maps the full grid
onto `{0,...,d^N-1}`. Its coefficient bit length is only `O(N log d)`.
Thus locating an injective code is not the difficulty here.

However, any nonzero ordinary univariate polynomial vanishing on every
coded grid point has numerical degree at least `d^N`. A polynomial
recovering even the least digit `b_1` on this full interval must have degree
at least `d^(N-1)`: it has the distinct roots
`0,d,2d,...,(d^(N-1)-1)d`, and is not zero because its value at 1 is one.
This is an elementary degree count, not an arithmetic-circuit lower bound.

Substituting a coded scalar into the existing small-dimensional polynomial
or QE operation therefore does not automatically retain its quasipolynomial
bound: that operation charges numerical degree. Integer division recovers
all digits in polynomial bit time, so the degree statement does not forbid
a decoder using digit circuits, congruences or other compact representations.
Such a decoder must still select a minimum-energy feasible code from an
interval of numerical length `d^N`, with all coupled constraints retained.
A short binary description of that interval does not price this selection.

The full-grid size is realized by the coordinate interval construction on
the canonical integer lattice with its signed-permutation cyclotomic action.
That family itself is easy. It demonstrates the limitations of these stated
representation changes, not a difficult exact-SVP family or a lower bound
for all compact algorithms.

## Sparse supports and small slices remain constructive options

Every summand of F already depends on just ONE acquired linear measurement.
The high tensor degree is polynomial and its circuit is compact. Thus
small support of the acquired certificate is established. JL methods that
preserve each declared polylogarithmic-support tensor span remain compatible
with this result; the unresolved operation is selecting a COMPATIBLE global
minimizer from the joint zero locus, not finding low support for each term.

There is also a useful exact partial readout. Select q independent integer
rows from the acquired frame. There are at most `d^q` possible through-cap
root assignments. For each assignment k, Smith/Hermite arithmetic either
rejects `A x=k` as unattainable or gives an actual integer lift x_k and a
saturated integer kernel basis H. The child objective is exactly

    q(x_k+H z),                    z in Z^(N-q).          (5)

The full number of branches is quasipolynomial when q is polylogarithmic
and m is polynomial. This is an acquired affine-fiber cover, not an oracle
for its minimum: every surviving child still has ordinary dimension N-q,
retains its affine linear term, and need not preserve the original marking.
The operation is already implicit in the single-root interval readout and
the earlier [Schur-fiber work](../../SCHUR_FIBER_RADIUS.md), so it is not
claimed as a new uniform composition theorem. Selecting successive slices
without a new invariant can multiply the branch count up to `d^N`.

## The remaining readout operation in exact algebraic terms

In (2), multiplication by the quadratic energy q is diagonal, with the
rational values `q(x)` as eigenvalues. Exact SVP in the cap asks for the
smallest eigenvalue on the nonzero-point factors and a corresponding
original integer point. Radicality, real splitting, an explicit scalar code,
and the single SOS selector are all already available. Materializing the
product algebra, multiplication matrix, characteristic polynomial, or point
list can still require exponentially many entries.

An affordable contraction/selection procedure for this diagonal algebra
would be meaningful additional progress. The existing
[abelian separator recovery](../../ABELIAN_SEPARATOR_RECOVERY.md) prices
such operations under an acquired small-state decomposition, and
[nearest-neighbor transfer](NEAREST_NEIGHBOR_UNITARY_IDEAL_TRANSFER.md)
provides one concrete completed instance. Neither the interval certificate
nor equations (1)--(5) establish that decomposition for arbitrary G and J.

This note is an analytic derivation. The independent auditor completed full
saved-text review of the radical quotient, N+1-generator identity,
Borsuk--Ulam proof and total-output scope, mixed-radix degree bounds, affine
slices, and remaining energy readout. The review is recorded in
[GLOBAL_MEMBERSHIP_CERTIFICATE_INDEPENDENT_AUDIT.md](GLOBAL_MEMBERSHIP_CERTIFICATE_INDEPENDENT_AUDIT.md).
