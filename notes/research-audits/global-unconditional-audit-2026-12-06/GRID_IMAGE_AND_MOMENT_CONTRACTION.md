# The exact grid image and its bounded-order mixed moments

This supplies a direct interface from the
[global membership certificate](GLOBAL_BOUNDED_DEGREE_MEMBERSHIP_CERTIFICATE.md)
and its [adaptive degree refinement](ADAPTIVE_INTERVAL_FRAME_DEGREE.md) to
exact integer-image arithmetic and tensor contraction. It does not supply
a uniformly successful membership filter or minimum-energy readout.
This is an unsealed mathematical note: no fixture, source import,
experiment, historical replay or frozen-file change accompanies it.

The main contraction antecedent is
[packed graph moments](../../PACKED_GRAPH_STATE.md), which already prices
membership and energy moments at polynomial bit cost after graph reduction.
Its [implementation](../../../code/experiments/packed_graph_moments.py) uses exact
interval power sums. Here the original dense metric is retained directly
in the newly acquired dual grid. Existing
[abelian separator joins](../../ABELIAN_SEPARATOR_RECOVERY.md),
[hidden glue packages](../../HIDDEN_GLUE_PACKAGES.md) and
[physical phase cut-rank contraction](../../PHYSICAL_PHASE_CUT_RANK.md)
already price the relevant image and width operations; none supplies a
uniform small-width premise for this grid.

## 1. An exact cap-preserving image adapter

Work in the original lattice `Z^N`, with positive rational Gram `G`,
integral isometry `J`, and verified original incumbent of squared energy
`B>0`. Let the independent integer dual rows form the nonsingular matrix
`D`. The completed frame consists of rows of `D` and `R=I-KD`, where
`K` is integral. It generates all of `Z^N` because `I=KD+R`.

Use either the uniform widths or the acquired adaptive widths. Write
`m_i` for the width belonging to designated independent row `D_i`, and set

    y=Dx,       H=D^(-T) G D^(-1),
    Q_D=product_i ([-m_i,m_i] intersect Z),
    Lambda_D=D Z^N subset Z^N.

There is one grid point per real word in this chart. Original integrality
is exactly `y in Lambda_D`; the image must NOT be replaced by its primitive
saturation `Z^N`. The quadratic identity is exact:

    q(x)=y^T H y.                                             (1)

For the uniform or adaptive SOS `F`, define `Fhat(y)=F(D^(-1)y)`.
On the independent integer grid,

    Fhat(y)=0 and y^T H y<=B
      iff y in Lambda_D and y^T H y<=B.                       (2)

For the forward implication, the real zero-locus theorem and full-dual
generation force `x=D^(-1)y` to be integral. For the reverse implication,
every original frame reading and every `J`-rotate is integral and, by its
verified dual-norm bound, lies in its declared interval. All interval
polynomials therefore vanish. The same Cauchy bounds on the designated
rows show that every through-cap original word already belongs to `Q_D`.

Thus cap readout may replace all residual and rotated interval equations
by the single exact image condition in (2). This does not assert that
`Fhat=0` and `Lambda_D` coincide outside the cap: the former also imposes
all the finite interval restrictions.

Smith normal form `U D V=S=diag(s_1,...,s_N)`, with unimodular integer
`U,V`, gives a complete finite-group presentation:

    y in Lambda_D iff (U y)_i=0 mod s_i for every i.           (3)

All transforms, lifts and (1)--(3) are verified by exact integer/rational
identities. Their acquisition has polynomial bit cost in the written
matrices and does not enumerate `|det D|`.

Zero corresponds to `y=0` and is still present. For nonzero SVP readout
exclude it explicitly. If the original Gram is integral, `q>=1` is an
equivalent exclusion on the image; for a rational Gram there is no
unscaled unit-energy assertion. Product-grid moment calculations may
subtract the known contribution of `y=0` when it is in the queried box,
including its contribution to a constant polynomial.

## 2. The written size of the generic acquired quotient

For `D` made from ALL indexed outputs of the dual B(b) call, use its full
guarantee `||D_i||<=Phi_N lambda_i(L*)`, not just the largest-vector bound.
Hadamard and Minkowski's second theorem for the Euclidean unit ball give

    |det D|
      = det(span_Z{D_i})/det(L*)
      <= Phi_N^N product_i lambda_i(L*)/det(L*)
      <= Phi_N^N 2^N/vol(B_2^N)
      = exp(O(N log(N+1))).                                 (4)

Here determinants in the ratio use the dual metric; the ratio is exactly
the integer-coordinate index. Since `Phi_N<11N`, the finite quotient has
`O(N log(N+1))` order bits independently of original metric height. Its
NUMERICAL order can still be exponential, so (4) does not justify listing
the quotient or a separator. For an arbitrary replacement `D`, including
a separately acquired collection of scalar orbits, (4) needs its own
product/index proof; it is not inferred from invertibility alone.

The baseline adapter only claims polynomial written-height bounds for
the coefficients of `H` and `a_j J^k D^(-1)`. No dimension-only bound for
these coefficients is assumed here.

## 3. Exact mixed moments on the independent product grid

The following statement is independent of the metric/module promises.
Let `Q=product_i ([l_i,h_i] intersect Z)` be a written integer box, let
`H` be any written rational symmetric matrix, and let

    P(y)=sum_(ell=1..L) h_ell(c_ell y),
    E(y)=y^T H y,        deg h_ell<=Delta.                    (5)

All coefficients are rational. The case used here is `P=Fhat`,
`L<=Mn<=2Nn`, and

    h_(j,k)(T)=f_j(T)^(2s),
    Delta=max_j 2s(2m_j+1),
    c_(j,k)=a_j J^k D^(-1).                                 (6)

For every nonnegative `a,b` with `a+b<=t`, the exact moment

    M_(a,b)(Q)=sum_(y in Q) P(y)^a E(y)^b                     (7)

can be acquired using

    [(L+1)(Delta+1)(N+1)(t+1)]^O(t+1)

arithmetic operations, with fixed-polynomial dependence on the original
written coefficient heights and interval endpoint bit lengths. The zero
moment is the box cardinality, including empty-box handling. Coordinate
pins or interval-prefix restrictions merely change the endpoints; all
polynomials, coordinate transforms and coefficients stay fixed.

### Direct generating-function proof

Expand `P^a` over at most `L^a` ordered ridge choices and `E^b` over at
most `N^(2b)` ordered quadratic monomials. A term is a product of at most
`a` univariate ridge polynomials, multiplied by a coordinate monomial of
total degree at most `2b`. If the latter contributes exponent `r_i` at
coordinate `i`, form the truncated exponential-generating factor

    E_i(z_1,...,z_a)
      =sum_(v=l_i..h_i) v^(r_i)
         exp(v sum_j c_(j,i) z_j),

retaining degrees `0..Delta` in each `z_j`. The product of these `N`
factors has `(Delta+1)^a` stored coefficients. Its coefficient of `z^alpha`,
multiplied by `product_j alpha_j!`, is the required marked ridge moment.
Contract it against the coefficients of the chosen `h_j`.

Only coordinate power sums through degree `a*Delta+2b` are needed.
They follow exactly from

    (k+1) sum_(v=l..h) v^k
      =(h+1)^(k+1)-l^(k+1)
        -sum_(j<k) binom(k+1,j) sum_(v=l..h) v^j.

Consequently no numerical interval-length scan is required. Even naive
multivariate convolution and the displayed ordered expansions fit the
claimed bound. When `a=0`, only marked coordinate power sums remain.

### Equivalent exact tensor representation

Updating powers of a partial linear sum by the binomial theorem gives an
explicit tensor train for `h(c y)` of bond at most `Delta+1`. Direct sum
therefore gives `P` bond at most `L(Delta+1)`. A dense quadratic has an
exact train of bond at most `N+2`: retain the constant, open linear
cross-term contributions, and accumulated quadratic value. Pointwise
products use Kronecker products, so `P^a E^b` has a written train of bond
at most

    [L(Delta+1)]^a (N+2)^b.                                 (8)

At each leaf sum the matrix-polynomial entries by the same exact interval
power sums. This proves (7) without a small cut-rank hypothesis on `H`.
It is a bound for these MOMENT polynomials, not for a zero or threshold
indicator. Exact rank compression is optional and is charged if used.

## 4. Numerical degree, coefficients and circuits are all charged

The statement requires the actual univariate polynomials, or a supplier
that writes their coefficients within the charged cost. It is not a
claim of polynomial-time coefficient extraction from an arbitrary circuit
whose numerical degree is exponential in its description.

For (6), the product formula supplies `f_j` by ordinary univariate
multiplication, followed by the indicated power. A dense coefficient
array of length `2s(2m_j+1)+1` suffices; an `N`-variable coefficient array
is never required. With `d_j=2m_j+1`, the coefficients of `f_j` have
`O(d_j log(d_j+1))` bits after a common denominator `d_j!` is chosen.
Those of `f_j^(2s)` have
`O(s d_j log(d_j+1)+log(s+1))` bits, up to absolute constants.
All univariate expansion work is polynomial in these numerical degrees
and bit bounds and is included before (7).

The original compact circuit itself costs
`O(n sum_j[N+m_j+log(s+1)])` arithmetic operations, in addition to row
acquisition. That smaller circuit bound must not be confused with the
dense univariate coefficient-writing cost or the mixed-moment cost.

In the contraction, a common denominator for input rationals, raised to
`O(t(Delta+1)+2b)` as needed, bounds denominator bits. Interval product sizes,
endpoint powers, factorials and rational row coefficients bound numerator
bits polynomially in `N,t,Delta`, the supplied heights and endpoint bit
lengths. This also bounds intermediate exact sums after fixed denominator
clearing. Tensor-path counts contribute only their logarithm to this bit
bound. The dependence on original height has a fixed polynomial exponent;
it is not raised to `t` by the combinatorial expansion.

For the global or adaptive construction, `L` and `Delta` are polynomial
in `N`, with the adaptive logarithmic factor charged. At fixed module
rank and `t=polylog(n+1)`, (7) has QP cost in conductor degree and
fixed-polynomial cost in written input/output height. The cost of the two
approximate preprocessing calls and their failed attempts is separate and
remains as stated in the global theorem.

## 5. What this does not contract, and the existing width interfaces

Equations (7)--(8) are moments on the INDEPENDENT product grid, with the
complete defining polynomial and original energy retained. They are not
the filtered sums

    sum_(y in Q, P(y)=0) E(y)^b,
    sum_(y in Q intersect Lambda_D, E(y)<=B) 1,

and do not establish a successful low-order filter, a count or a minimum.
Powers, sketches or small final tensor rank cannot silently replace these
missing operations. The
[first-shell sign tensor analysis](../../FIRST_SHELL_SIGN_TENSORS.md)
already distinguishes a compact final indicator from its possibly large
intermediate ranks. The
[inverse-train learner](../../LEARNED_NATIVE_INVERSE_TENSOR.md) supplies
exact acceptance under actual rank bounds, not a uniform rank theorem.

For an exact image-aware join, retain the actual Smith group generated
by the columns in (3), with common side subgroup
`W_S=<columns on S> intersect <columns off S>`. Dense energy across the
same cut contributes the rational cross matrix `H_(S,Sc)`.
The abelian separator operations price exact coset joins by their actual
written table sizes; the phase/moment operations price quadratic joins
by actual cross ranks and moment degrees. Rational LDL can instead make
energy additive, but its transformed integer image must be retained
exactly. Hidden glue packages already acquire suitable groups and trees
when their bounded-width premise holds.

Neither fixed module rank nor circulant notation supplies that premise.
[Scalar Schur analysis](../../SCALAR_SCHUR.md) gives a unary split with
cross rank `n/2`; eliminating a real block leaves its affine INTEGER
closest-point correction. [Schur periods](../../SCHUR_PERIODS.md) show
that even a nonzero unary coupling can have exponentially many fractional
classes. These are limitations of the specified interfaces, not lower
bounds against every possible contraction algorithm.

The immediate reusable operation is therefore the verified handoff
`(D, Lambda_D, H, Q_D, ridge bank)` and its exact pinned mixed moments.
Uniformly affordable filtered readout remains an additional theorem.

## Review scope

The independent proof auditor checked the generating-function contraction
and its numerical-degree/bit accounting before this note was written:
ordered ridge choices, quadratic expansion, interval moments and naive
convolution give the stated bound. It explicitly distinguished product-grid
moments from filtered counts or a minimum. The auditor subsequently
completed full saved-text review; the parent also full-read the proof.
Both passed, with the displayed O(t+1) exponent including the t=0
endpoint/cardinality work. No orbit-adapted replacement for D is needed
for this baseline statement.

The separately reviewed [paired-seed construction](SHORT_MODULE_GENERATOR_ACQUISITION.md)
supplies an optional orbit basis D with the same index bound, signed
block-shift action, and centered extra measurement coefficients of
O(N log N) bits. In that chart the membership circuit has dimension-only
coefficient height; the dense transformed energy retains its charged
original height. The proofs above apply unchanged with at most 2N ridges.
