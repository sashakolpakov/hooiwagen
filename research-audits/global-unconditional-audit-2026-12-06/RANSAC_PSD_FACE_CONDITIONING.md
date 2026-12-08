# Rigidity-backed RANSAC: condition the positive face before sampling

This note gives an input-only, polynomial-bit conditioning step for a
declared family of acquired quadratic relations. It also gives an exact
example in which the full family has one projective zero, but independent
random weights find a positive relation with exponentially small
probability. Conditioning removes that failure on the example. It does
not prove that every lattice input admits a useful conditioned family.

The input consists of Hermitian matrices C_i over Q(i) whose equations
b* C_i b=0 are certified for every candidate norm-coefficient vector b.
Their acquisition is separate. Positive combinations yield linear kernel
equations by [positive relation descent](POSITIVE_RELATION_COEFFICIENT_DESCENT.md).

## A rigid zero set need not give large sampling mass

Fix r>=2 and write b=(z,t) in C^(r-1) x C. Set

    v_i=e_i                    for 1<=i<r,
    v_r=-sum_(i=1)^(r-1) e_i,
    C_i = [ I_(r-1)   v_i ]
          [   v_i*      0  ].

All C_i are indefinite. Their sum is r diag(I_(r-1),0), so their common
projective zero set is exactly z=0. For real weights y, put
s=sum y_i and w=sum y_i v_i. Their combination is

    C(y) = [ s I   w ]
           [ w*    0 ].

A PSD matrix with zero diagonal entry has its corresponding row and
column zero, by its two-by-two principal minors. Thus C(y)>=0 iff w=0
and s>=0, equivalently

    y_1=...=y_r>=0.                                      (1)

Independent weights uniform in {1,...,H} therefore find a positive
combination with probability exactly H^(1-r). Each accepted combination
has rank r-1 and finds the unique ray. No strict subset of the C_i has a
nonzero PSD combination: extend its weights by zero and apply (1).

Small generic equation sketches also retain extra solutions here. In
the chart t=1 they have form s_j||z||^2+2 Re(w_j* z). If k<=r-1 gradients
at z=0 are independent, the real implicit-function theorem gives a local
zero set of dimension 2(r-1)-k>0. This is not a general lower bound:
the deterministic sum above solves the example immediately.

## One-pass rational stress conditioning

For any supplied C_1,...,C_k, solve the rational linear program

    d_j>=0,       sum_j d_j=1,
    sum_j d_j (C_i)_(jj)=0       for every i.              (2)

A feasible D=diag(d_j) is nonzero PSD and trace-orthogonal to the relation
span. Every PSD combination C in that span satisfies
Tr(DC)=sum_j d_j e_j* C e_j=0. Each term is nonnegative; consequently
C e_j=0 whenever d_j>0. All positive coefficient weights therefore obey
the acquired rational linear equations

    sum_i y_i C_i e_j=0          whenever d_j>0.           (3)

Compute their real rational nullspace, splitting real and imaginary
parts. Restricting the proposal sampler to it retains every feasible
positive hypothesis and uses no unknown short vector or target ray.

For a written dictionary of nonzero w_a in Q(i)^r, the same operation is
available through the LP

    lambda_a>=0,       sum_a lambda_a=1,
    sum_a lambda_a w_a* C_i w_a=0       for every i.

Then D=sum_a lambda_a w_a w_a* is nonzero PSD. Every PSD combination
kills each w_a with lambda_a>0. Coordinate vectors recover (2).
Rational LP, nullspaces, denominator clearing and exact PSD checks have
polynomial bit cost in the written dimensions and coefficient heights.

For the displayed family, (2) returns D=e_r e_r*. Equations (3) are
y_1=...=y_r. Draw a positive a uniformly in {1,...,H}, set every y_i=a,
and verify PSD and the kernel exactly. Every trial succeeds and returns
ker C(y)=C e_r. The former H^(1-r) success mass becomes one.

Only one conditioning pass is priced. An infeasible LP declines. A
large conditioned space has no claimed universal sampling mass. No
unbounded iterative facial-reduction height bound is assumed.

## Global scope

Accepted positive combinations give exact coefficient equations on all
candidates because the input relations already held on all candidates.
[Relative-norm gcd readout](RELATIVE_NORM_POLYNOMIAL_LATTICE_ACQUISITION.md)
and [finite quadratic-ray readout](FEW_QUADRATIC_RELATION_READOUT.md) can
then produce a finite field-line cover under their stated conditions.
Empirical consensus on sampled words cannot replace these premises.

The unresolved global theorem is a uniform success bound for an
input-derived proposal and conditioning rule that produces a validated
useful cover or exclusion, including below-minimum thresholds. The
[projective norm RANSAC audit](PROJECTIVE_NORM_RANSAC_AUDIT.md) prices
individual exact hypotheses and another small-mass sampler. Random
sketching can preserve an acquired polynomial zero set without acquiring
the missing relations. This distinction also applies to tensor sketches.

No numerical experiment or frozen artifact was changed.

## Realization inside an integral relative-norm bank

The support example is not restricted to abstract coefficient vectors.
Let E contain Q(i), [E:Q(i)]=m, take the free module O_E^2, and set

    q(z1,z2)=M av(|z1|^2)+av(|z2|^2),
    M=64m^2,                 cap B=1.

Write Norm_(E/Q(i))(z1-Z z2)=sum_(j=0)^m A_j Z^j. The input-derived
holomorphic coefficient Gram is diagonal with entries

    kappa_j=binomial(m,j) M^(-(m-j)).

Indeed the evaluation kernel is (M^-1+a conjugate(b))^m, and extracting
its two coefficient indices gives this diagonal matrix. For j<m,

    kappa_j <= (1+M^-1)^m-1
             <= m/(M-m) <= 1/63 <1.

The middle inequality follows by bounding binomial(m,l)<=m^l and the
resulting geometric series. Every A_j, j<m, is Gaussian-integer-valued,
so these bounds independently certify A_j=0 throughout the cap-one ball.
The last coefficient A_m is unconstrained and the actual axis z1=0
contains minimum words.

Set r=m+1 and b=(A_0,...,A_m). The equations b* C_i b=0 above are therefore
acquired integral polynomial consequences of those linear coefficient
relations. Their full projective coefficient zero set is the physical
axis b proportional to e_m, yet every positive combination in this chosen
quadratic dictionary still needs all r matrices. The matrices also belong
to the rational span of the full interpolated absolute-norm grid, whose
Hermitian coefficient-space span is complete.

This transfer demonstrates representation dependence, not a difficult
lattice family: the original relative coefficient basis already gives
one-sparse certified relations, while dense summation or stress conditioning
repairs the deliberately unhelpful quadratic presentation. It cannot
exclude an input-only adaptive aggregation strategy.
