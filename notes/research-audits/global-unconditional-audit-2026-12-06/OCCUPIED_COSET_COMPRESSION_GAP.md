# What must replace explicit occupied-coset acquisition

The new generic unitary transfer successfully acquires its finite groups from
the written basis and charges every transfer. Its remaining dependence on the
numerical index N is real. Bounded energy supplies a cheap necessary filter,
but does not presently supply a cheap exact list of successful cosets. The
next useful operation must aggregate the cost and membership conditions
jointly, or return one improvement without acquiring that list.

This assessment follows the independent
[generic implementation review](generic-unitary-theta/INDEPENDENT_REVIEW.md)
and discussion with its author and the proof auditor. No new large numerical
experiment was run.

## Necessary eligibility and actual occupancy are different

Put A=I intersect R, X=R/A and Y=I/A, with |X|=|Y|=N. Center a representative
of t in Y coordinatewise to x0(t). Its baseline E0(t)=||x0(t)||² satisfies
E0(t)<=n/4. It is an exact lower bound for that fractional class, without
requiring any ideal-membership optimization. Consequently **every** coset
passes this filter whenever B>=n/4. In particular, taking the guaranteed
canonical-unitary cap B=n does not discard any coset.

The frozen examples distinguish eligibility from success:

| Fixture and cap | Baseline-eligible cosets | Cosets occupied at positive energy | Occupied including the origin |
|---|---:|---:|---:|
| Degree 32, N=193, B=4 | 193 | 193 | 193 |
| Degree 4, N=697, B=2 | 697 | 32 | 33 |
| Degree 4, N=289, B=2 | 289 | 32 | 33 |
| Degree 8, N=49, B=2 | 49 | 48 | 49 |

These counts were independently extracted from the saved complete transfers.
All 195 tiny ordinary-ball vectors and all 15 saved witnesses were separately
checked. The small successful counts in the N=697 example do not make its
acquisition free: the current implementation first prices all 88 scalar
orbits, including the empty ones.

Define positive occupancy precisely:

    O_B^+ = {t in Y : there is x in t with 0<||x||²<=B}.

An exact procedure acquiring this set already decides threshold-SVP by
testing whether it is empty. An origin-inclusive occupied-label list does
not quite do that: its zero label is always present, and a separate zero-fiber
decision remains. For a particular nonzero label, occupancy is a bounded
closest-vector problem in the translate x0+A. Renaming these decisions as
preprocessing does not price them.

## Even a correct output-sensitive list can be too large

Let i=X^(n/2), u=(3+4i)/5=(2+i)/(2−i), and I=uR. Then u*bar(u)=1, so the
written basis u, uX, ..., uX^(n−1) has Gram identity and the minimum is 1.
Its intersection index is N=5^(n/2): each coefficient pair (j,j+n/2) is the
same rational planar rotation and has intersection index 5.

For S subset {0,...,n/2−1} and signs epsilon_j, the vectors

    u * sum_(j in S) epsilon_j X^j

have energy |S| and occupy distinct cosets modulo A. Indeed their difference
has paired coefficients 3d_j/5 and 4d_j/5 with d_j in {−2,−1,0,1,2}; it can
be integral only when every d_j=0. At B=n/8, for n divisible by 8, this gives
at least

    binomial(n/2,n/8) * 2^(n/8) >= 2^(3n/8)

actually occupied nonzero cosets, or at least that count divided by 2n after
scalar-orbit quotienting. Thus even a perfect occupied-coset enumerator cannot
give a uniform quasipolynomial **theta-prefix** algorithm by listing its
output. This is an output-size example on an easy input, not SVP hardness.
An adaptive one-minimum algorithm can stop at energy 1 and is not excluded.

Norm-one transport by u^(-1) immediately turns this family into R. More
generally, existing prescribed-generator recovery solves the principal
canonical-unitary class without scanning a large presented quotient. Such
preprocessing is useful and must not be excluded by an argument about one
bad presentation.

However, [the independent small-index chart count](unitary-index-coverage/README.md)
shows that for almost all ordinary unitary classes **every** norm-one scalar
chart has N>n^((1/4−epsilon)n). That result applies inherited small-ideal and
class-number bounds to the intersection index. The easy principal example
and the typical-class count are separate statements; they do not prove that
the same hard-index inputs have exponentially many occupied cosets at their
first nonzero grade. Arbitrary unmarked isometries and other representations
are also outside the scalar-chart count.

## What moments and event queries actually buy

The [large-prime event assessment](unitary-neighbor-windows/README.md) stores
all centered-coordinate functions by 128 succinct rank/select descriptors.
Expanding fixed-floor intervals would still require over two billion pieces
on that frozen input. Its raw-response distinctions concern normalized cost
products before the integer-grade filter; they are not occupied-coset counts.

The peer's [weighted floor-sum computation](../../../code/research-audits/global-unconditional-audit-2026-12-06/unitary-neighbor-moments/check.py)
prices the first two baseline moments without scanning the numerical prime.
This is useful aggregation, but it concerns E0. The finite-group syndrome
and energy integrality conditions still determine whether any compatible
lift exists. A favorable baseline moment bound therefore cannot be promoted
to a count of successful cosets or an SVP witness.

Even knowing finitely many moments of the *actual* energy distribution would
need an additional structural theorem to decide an exact empty grade. For
unrestricted finite distributions, the signed weights
(-1)^j binomial(k+1,j) at energies 1+j, j=0,...,k+1, have all moments through
degree k equal to zero while changing mass at energy one. Splitting their
positive and negative parts, and adding an origin to each, gives nonnegative
integer distributions with those same moments and different first grades.
This elementary observation does not assert that both distributions occur
as lattice theta series; it identifies the missing implication in a
moment-only argument.

## A concrete missing closure lemma

The next falsifiable target is simultaneous **congruence-diagonal extraction**
from the compact coordinate-cost factors. Use one common odd denominator d
for I. For each HNF-box label t of Y, write its centered representative as
a(t)/d, let k0(t)=sum a_j(t)^2/d, and let s(t) in X be the required integral
shift. Canonical integrality ensures k0(t) is an integer. In the group algebra
of X, define

    P_t(z,y) = z^k0(t) * product_j
                 sum_(|v|<=floor(sqrt(B))+1)
                   z^(d*v²+2*a_j(t)*v) y^[v*e_j].

The theta coefficient at integer grade m is exactly

    sum_(t in Y) [z^(d*m) y^s(t)] P_t(z,y).        (1)

The initial label box, centered affine-floor maps and coordinate factors all
have compact arithmetic descriptions. What is missing is a proven compact
representation closed under multiplying these factors and taking the
**joint diagonal** in (1), with total acquisition, failed branches and
coefficient bit costs bounded by 2^polylog(n) poly(written input size).
Listing N labels, dB exponents, all refinement intervals, or every surviving
physical vector fails that requested bound.

For the original one-minimum objective, a weaker target is sufficient:
decide whether any positive coefficient in (1) lies below a verified incumbent,
and recover one contributing (t,v) if so. This does not require a full shell
or all theta coefficients. A proposed representation should state exactly
which product, truncation and diagonal operations it supports and prove
their size bounds. Those closure claims can be tested or falsified directly;
calling an exact occupied-fiber test inside them would merely move the same
unpriced optimization.

No such closure lemma is established by the current moments, rank/select,
HNF acquisition or generic transfer. The implemented numerical-index DP is
a correct benchmark and fallback for this stronger arithmetic operation,
not its quasipolynomial proof.
