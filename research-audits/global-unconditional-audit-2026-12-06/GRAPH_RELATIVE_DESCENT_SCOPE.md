# Two explicit graph charts do not create a new denominator reduction

The relative-denominator descent test is a valid input-only operation, but on a
canonical coefficient graph its natural physical chart passes only exact
subfield extensions. Moving to the obvious free graph basis makes the
annihilator trivial and transfers the same obstruction to the metric test.
These are statements about two specified charts, not about all possible charts.

Let R_n=Z[X]/(X^n+1), Q=2^k and
Gamma_H={(x,y) in R_n^2 : y-Hx in Q R_n}. Fix m dividing n, m<n, put e=n/m,
Y=X^e, and write H=sum_(0<=j<e) X^j H_j(Y). Let pi_m=1-Y and pi_n=1-X.

## Natural physical coefficient chart

Define t=min_(j>0) v_(pi_m)(H_j), with valuations capped at mk. The lower-field
intersection is exactly

    U = {(x,H_0 x+Qz) : x in I, z in R_m},
    I = pi_m^(mk-t) R_m.

Indeed each foreign component H_j x must vanish modulo Q. Since Q R_m is the
power pi_m^(mk) R_m up to a unit, those conditions are exactly x in I. The
extension U_n=R_n U agrees with Gamma_H on the first-coordinate ideal I R_n.
Projection to the first coordinate therefore gives

    Gamma_H / U_n = R_n / pi_n^a R_n,
    A = pi_n^a R_n,   a=e(mk-t),   W=a,   c=min(e,a).

Here c is the number of generators over R_m; the dyadic prime is totally
ramified of relative degree e. If a is nonzero, then a is a positive multiple
of e, so c=e=n/m. The rank-two descent requirement

    c <= delta*n/(4m^2),   delta<=1,

would imply 1<=delta/(4m), which is impossible. Thus this chart passes the test
only when a=0, equivalently H lies in R_m modulo Q. Then Gamma_H is already an
exact orthogonal extension of the lower-field graph in the coefficient metric.
This conclusion applies to every dyadic Q and every scalar graph row H.

## Standard free graph basis

Use the free R_n-basis (1,H),(0,Q). The module becomes R_n^2, so its annihilator
test is trivial. Its Hermitian metric at a complex embedding is

    G = [[1+|H|^2, Q conjugate(H)], [QH, Q^2]].

Write h_0=Tr_(K_n/K_m)(H)/e and
v=Tr_(K_n/K_m)(|H|^2)/e-|h_0|^2. For beta=Tr(G)/e, the lower diagonal entry of
G-beta/2 is Q^2/2. Its Schur complement is exactly

    (1-v)/2 - |H-h_0|^2.

The relative mean is (1-3v)/2. The global normalized trace of v equals the sum
of squares of all foreign power-basis coefficients of H. If H is integral and
literally outside K_m, this sum is at least one, so the Schur complement has
negative global mean and fails positivity at some embedding. Therefore this
chart fails the theorem's delta=1/2 comparison. Its delta=1 option requires the
metric itself to descend, which also forces H in K_m. Replacing H by a congruent
row first can remove foreign multiples of Q. Basis changes defined over K_m
preserve this PSD comparison and cannot fix its failure.

Arbitrary basis changes over K_n are not covered. Finding such a chart, and
solving the acquired child when a gate passes, remain separate operations.

## The fixed dense degree-eight case

For Q=16 and the centered public row
H=(2,-1,2,-4,7,1,5,-2), the exact values are:

| Base degree m | Relative degree e | Minimum foreign valuation t | Annihilator exponent a | c | Foreign coefficient energy |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 8 | 0 | 32 | 8 | 100 |
| 2 | 4 | 0 | 32 | 4 | 51 |
| 4 | 2 | 2 | 28 | 2 | 22 |

All natural-chart tests decline. The global mean Schur complements in the
standard free basis are respectively -299/2, -76 and -65/2, so those metric
tests also decline. These calculations do not prove that no useful chart exists.
The quotient and Schur-complement arguments were independently checked by the
proof-audit agent before this note was written.
