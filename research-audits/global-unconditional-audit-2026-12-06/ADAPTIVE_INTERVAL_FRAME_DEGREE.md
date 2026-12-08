# Nearest-plane completion and adaptive interval degree

This refines the representation and degree of the
[globally acquired interval certificate](GLOBAL_BOUNDED_DEGREE_MEMBERSHIP_CERTIFICATE.md).
That uniform theorem is unchanged. The refinement does not supply a
minimum-energy readout algorithm. No experiment, candidate arithmetic,
source import, compilation or historical replay accompanies this note.

The nearest-plane idea has direct repository antecedents.
[Native dual shell residuals](../../NATIVE_DUAL_SHELL_RESIDUAL.md) reduce
original generators modulo a short independent scalar orbit, retain full
generation, and bound each residual's squared norm by `n*q(a)/4`.
[Conductor target flags](../../CONDUCTOR_TARGET_FLAGS.md) use the general
half-square-root-of-summed-Gram--Schmidt-squares bound, including nonfree
modules. Here those operations improve the globally acquired dual frame.

## Exact nearest-plane completion

Use the original integer coordinates, positive rational Gram `G`, and
integral isometry `J` with `J^n=-I`, in ordinary dimension `N>=2`.
Let `B` be the original incumbent supplied in the uniform construction.
Write `mu` for the true squared minimum and put `a=11N`.
The two approximate-vector calls give

    mu <= B <= a^2 mu,
    max_i ||d_i||_(G^-1) <= a N/sqrt(mu),

where the independent integer dual rows `d_i` form the nonsingular
integer matrix `D`. Their acquisition scope is checked in the
[paper-source audit](PAPER_BB_DUAL_PREPROCESSING_SCOPE_AUDIT.md).

Apply exact Babai nearest-plane to each original dual basis row `e_j`
in the lattice with row basis `D`, using the metric `G^-1`. Descend through
the rational Gram--Schmidt vectors and use a fixed nearest-integer tie rule.
If the returned lattice row is `k_j D`, retain

    r_j=e_j-k_j D,             K=(k_j)_j,             R=I-KD.

Each `k_j` is integral, so every residual is integral and `I=KD+R` proves
that the nonzero rows of `D,R` generate the entire original dual. No
enumeration of the finite index of the row lattice of D is required.
The `N` original independent rows remain designated among the at most
`M<=2N` retained rows `a_j`.

Nearest-plane leaves a residual `r_j=sum_i epsilon_i d_i*`, with
`|epsilon_i|<=1/2`. Orthogonality therefore gives

    ||r_j||^2 <= (1/4) sum_i ||d_i*||^2
               <= (N/4) max_i ||d_i||^2.                 (1)

No LLL-reducedness hypothesis is used. Consequently

    sqrt(B) max_j ||a_j||_(G^-1)
       <= 121 N^3 max(1,sqrt(N)/2).                     (2)

For `N>=4` the right side is `(121/2) N^(7/2)`.
Rational Gram--Schmidt, nearest-plane and the identity checks have
polynomial bit cost in the written matrices. Determinant bounds control
the fixed Gram--Schmidt denominators and intermediate coefficient heights.

## Per-row widths and a strict powered sum

For each retained row acquire the smallest integer `m_j>=1` satisfying

    m_j^2 >= B a_j G^-1 a_j^T,

using rational comparisons and integer square roots. Set `d_j=2m_j+1` and

    f_j(T)=binom(T+m_j,d_j)
          =product_(u=-m_j..m_j)(T-u)/d_j!.

Use the same width on all J-translates of a row. Their dual norms agree
exactly. Each f_j is odd, is integer-valued at every integer, and has the
simple real roots `-m_j,...,m_j`. The
[interval estimate](INTEGER_INTERVAL_SPARSE_TENSOR_CERTIFICATES.md) gives

    |f_j(T)| <= 1/(4d_j) <= 1/12       for |T|<=m_j.

Choose the smallest positive integer s with `Mn < 12^(2s)` and define

    F_s(x)=sum_(j=1..M) sum_(k=0..n-1)
                  f_j(a_j J^k x)^(2s).                 (3)

Then throughout the real cap ball,

    0 <= F_s(x) <= n sum_j (4d_j)^(-2s)
                 <= Mn/12^(2s) < 1.                   (4)

The sharper exact rule is to choose the smallest positive s satisfying
`n sum_j (4d_j)^(-2s)<1` directly. It never needs a larger s than the
coarse rule, and testing successive s takes only `O(log(Mn+1))` exact
rational comparisons. Equality is not accepted as a strict gate.

F_s is integer-valued on the original lattice and exactly J-invariant:
shifting the orbit sum replaces its first term by the same even power
evaluated at the negative argument. Thus every through-cap lattice word
makes F_s zero.

Conversely its real zero set consists exactly of the points satisfying

    a_j J^k x in Z intersect [-m_j,m_j]   for every j,k.

Full-dual generation forces those points to have integer original
coordinates, and the independent rows make this set finite. Therefore

    {x in R^N : q(x)<=B, F_s(x)=0}
        = {x in Z^N : q(x)<=B}.                        (5)

Powering preserves the adaptive bank's real zero set. The smaller widths
can remove points from the old uniform grid OUTSIDE the cap; global
equality with that older grid is not claimed. Both constructions have
the cap equivalence (5). Zero remains present and must be excluded in SVP
readout.

## Radicality: keep the independent equations unpowered

For each designated row of D keep its unpowered equation
`f_j(d_j_row x)=0`; here `d_j_row` denotes the row, not the polynomial
degree. Let I_D be their ideal over Q. In coordinates `y=Dx`, these are
independent square-free univariate equations, so `Q[x]/I_D` is a finite
product of Q, indexed by their rectangular rational grid.

On every factor all residual values are rational real numbers. Their
even-power sum vanishes exactly when every residual vanishes. Thus

    (I_D,F_s)=(I_D, all unpowered interval residuals)

is the same split radical ideal. This is the
[finite-grid radicality argument](FINITE_GRID_RADICALITY_AND_SKETCH_READOUT.md)
with unequal interval widths. F_s alone can have complex extraneous
solutions. Replacing the independent equations themselves by powers can
introduce nilpotents and is not part of this assertion.

## Degree, circuits, bits and fallback

The degree is `2s max_j d_j`, hence `O(N^(7/2) log(N+1))` under (2),
instead of the uniform construction's `484N^4+2` bound. This is an
asymptotic upper bound; it does not promise an improvement on every
individual input.

A direct circuit computes each dense linear reading, its univariate
product, then its even power by repeated squaring. Its arithmetic cost is

    O(n sum_j [N+m_j+log(s+1)]),

in addition to acquiring the rotated rows. Constants `d_j!` have
`O(d_j log(d_j+1))` bits; the powered denominator has
`O(s d_j log(d_j+1))` bits. Row heights, exact arithmetic intermediates
and all input/output bit lengths remain charged. Polynomial work in these
quantities preserves the original QP-in-n, fixed-polynomial-in-input-height
bound. No expanded N-variable coefficient array is needed or priced.

Independent acceptance only needs the integer identities `I=KD+R`, the
original incumbent, rational row-norm inequalities, and the strict rational
score (4). The unknown mu and approximation inequalities are used to prove
acquisition cost, not to accept a supplied certificate.

The unchanged uniform certificate remains a fallback. A declared pipeline
may compare the proved degree or written circuit-size bounds and retain
either construction. Nearest-plane need not beat entrywise rounding on
every actual row; if both residuals are computed, choosing the smaller
verified residual independently for each e_j still retains an integral K
and `I=KD+R`. This optional comparison has polynomial cost. No empirical
speedup or minimum-readout improvement is asserted.

## A common width removes the worst-case logarithmic degree factor

There is a simpler alternative when minimizing the uniform degree bound
is preferable to retaining each row's smaller interval. From (2), set

    m=ceil(121 N^3 max(1,sqrt(N)/2)).

Use this same width on all rows and all their isometric translates, and
take the unpowered sum of squares

    F_common(x)=sum_(j=1..M) sum_(k=0..n-1)
                   binom(a_j J^k x+m,2m+1)^2.

There are Mn<=2N^2 summands, all readings have absolute value at most m
on the original cap, and m^2>=2N^2. The interval estimate therefore gives

    sup_(q<=B) F_common
       <= Mn/[16(2m+1)^2] < 1/64.

Consequently no additional power is needed for this common-width sum.
Its degree is 4m+2=O(N^(7/2)), and its direct orbit circuit has
O(Mn(N+m))=O(N^(11/2)) arithmetic operations. For N>=4 one can write
m=ceil((121/2)N^(7/2)). These ceilings are computed by integer square
roots and rational comparisons. Row heights and the O(m log(m+1))-bit
factorial denominator retain the previously proved bit-cost scope.

Full-dual generation gives the same exact cap membership as (5), and
the orbit sum is J-invariant. Keeping the independent coordinate
equations unpowered gives the same split radical presentation. The
common-width zero set outside the cap can differ from the per-row one.

This corollary uses the already established nearest-plane bound and
interval estimate; it was identified while composing
[exact projected-image certificates](EXACT_PROJECTED_IMAGE_CERTIFICATES.md).
It sharpens the uniform degree from O(N^(7/2) log(N+1)) to O(N^(7/2)).
Per-row widths can still give a smaller actual circuit on a particular
input, so this is an additional selectable construction. It changes
neither the original minimum-energy readout obligation nor its status.

## Review record

The parent completed full-text review of the construction and its prior
nearest-plane antecedents. The independent auditor checked the complete
saved note, including exact bit costs, the strict score, cap equivalence
and the unpowered radical presentation; see
[ADAPTIVE_INTERVAL_FRAME_INDEPENDENT_AUDIT.md](ADAPTIVE_INTERVAL_FRAME_INDEPENDENT_AUDIT.md).
Both reviews passed without an experiment or mathematical executable.
The root and proof auditor also checked the common-width corollary's
strict margin, degree, circuit count, invariance and exact zero-set scope
before its addition, then completed full saved-text review of the addition.
Both reviews passed without corrections or mathematical execution.
