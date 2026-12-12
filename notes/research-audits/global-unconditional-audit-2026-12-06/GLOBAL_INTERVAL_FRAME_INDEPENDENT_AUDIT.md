# Independent audit of the global interval-frame construction

The parent's proposed composition checks, including exact cyclic symmetry.
This is an acquisition theorem for a finite sparse-polynomial zero locus,
not a quasipolynomial procedure for minimizing over that locus. No arithmetic
experiment, source import, compilation, verifier or historical run was used.

## Source theorem and admissible dual

The primary statement is `MeetsTheoremBb` / `Theorem_Bb` in
[PartTwo.lean](../../research_sources/formal-math/lattices/PaperDefs/P01/PartTwo.lean),
with the actual proof `theorem_Bb` in
[Modules.lean](../../research_sources/formal-math/lattices/proof/QL/Papers/P01/Modules.lean).
These are the pinned sources already recorded in
[PUBLISHED_BOUNDARY.md](../../PUBLISHED_BOUNDARY.md). The statement returns
N independent original lattice words with the ORDERED inequalities

    ||y_j|| <= Phi_N nd_j(L) <= Phi_N lambda_j(L),
    Phi_N = (sqrt(N)+7)^2/(2 pi) <= 11 N.

Thus its first vector supplies a cap B at most `(11N)^2 mu`, where
`mu=lambda_1(L)^2`; it is not merely an upper bound for the last successive
minimum. The source's `SolvesWithZeroError` means a correct output or an
explicit failure symbol, correct with probability at least one half. Repeating
the two needed calls amplifies successful acquisition without false outputs.

For input `(G,J)` with `J^T G J=G` and `J^n=-I`, the metric dual in its
integer dual basis has Gram `G^-1` and action `J^-T`. This action is integral,
since `J^-1=-J^(n-1)`, and preserves the inverse Gram. It has the same marked
ring degree and module rank. The published input definition permits positive
rational Gram matrices; clearing a positive denominator if an auxiliary
interface requires it does not change the rescaled approximation inequalities.

The inherited running time is the published bound, quasipolynomial in n
for polylogarithmic ring rank, times a fixed polynomial in original bit length.
In particular the usual fixed-ring-rank regime is covered. No arbitrary-rank
polynomial claim is made. The source bounds output lengths by its step bound.

## An exactly generating frame with polynomial normalized width

Write `a=11N`. Apply the theorem to the dual. Its independent integer rows
`d_1,...,d_N` have norms at most `a lambda_N(L*)`. Banaszczyk's Euclidean
transference inequality `lambda_1(L) lambda_N(L*) <= N` gives

    max_i ||d_i|| <= a N / sqrt(mu).

This is Theorem 2.1 of the primary transference paper cited and source-checked
in [SMALL_MEASUREMENT_DEGREE_PREFLIGHT.md](SMALL_MEASUREMENT_DEGREE_PREFLIGHT.md).
It is a bound for lengths, not squared lengths.

Express each original dual basis row `e_j=sum_i c_ji d_i` over Q and set

    r_j=e_j-sum_i round(c_ji) d_i.

Every residual is an integer dual row. The rows `d_i,r_j` generate the entire
dual, since the displayed identity recovers every `e_j`. Their norms satisfy
`||r_j|| <= (N/2) max_i ||d_i||`; hence the weaker uniform bound

    max_j ||a_j|| <= a N^2/sqrt(mu),
    sqrt(B) max_j ||a_j|| <= a^2 N^2 = 121 N^4             (1)

holds for the at most `2N` nonzero rows retained. Rational inversion, rounding,
and exact HNF verification have bit cost polynomial in the acquired output
length and original input length. They do not enumerate the index of the
independent dual sublattice.

There is a particularly simple independent acceptance test: verify a nonzero
original incumbent of norm B, integer frame rows generating the whole dual,
and every rational inequality `B a_j G^-1 a_j^T <= m^2`, with
`m=121N^4`. These checks suffice for the final certificate. They do not need
to verify the unknown mu or the approximation promise of the acquisition
algorithm. The source theorem proves that suitable data are obtained within
the inherited resource bound.

## Sparse polynomial and exact symmetry

Set `d=2m+1` and

    f_m(T)=product_(k=-m..m)(T-k)/d!,
    F(x)=sum_j f_m(a_j x)^2,
    F_J(x)=sum_(k=0..n-1) F(J^k x).                       (2)

The endpoint estimate proved in
[INTEGER_INTERVAL_SPARSE_TENSOR_CERTIFICATES.md](INTEGER_INTERVAL_SPARSE_TENSOR_CERTIFICATES.md)
gives `|f_m(T)| <= 1/(4d)` on `[-m,m]`. All rotated rows in (2) are integer
dual rows of the same norm. Therefore

    0 <= F_J(x) <= 2N n/(16d^2) < 1       when x^T G x<=B.

The polynomial is integer-valued on the entire original lattice. Its degree
is `2d=484N^4+2`. The symmetric roots and odd degree make `f_m` odd; F is
even. Consequently `J^n=-I` proves `F_J(Jx)=F_J(x)` exactly.

Since (2) is a sum of real squares, its real zero set is precisely

    {x : a_j J^k x is an integer in [-m,m] for all j,k}.

Already the k=0 rows generate the entire original dual. This condition
therefore implies `x in L`; the independent rows also make the zero set
finite. Conversely every lattice point in the cap obeys all these intervals
by (1), so on the cap the zero set is EXACTLY `L intersect {q<=B}`.
Zero remains present; an SVP readout must exclude it explicitly.

There are at most `2Nn` univariate product summands. Including dense linear
measurements, a direct circuit has `O(Nn(N+m))` arithmetic operations. The
factorial denominator has `O(m log(m+1))` bits. Row acquisition and rational
coefficient heights retain the stated quasipolynomial-in-degree and
polynomial-in-original-height bounds. Expanding the polynomial in N variables
is neither required nor priced.

## What has and has not advanced

This combines the published approximate-minima theorem, standard dual
transference, elementary exact dual generation, and the previously proved
interval products. It removes the earlier hypothesis that a full measurement
frame with numerically small normalized widths was supplied. The resulting
globally acquired invariant circuit has polynomial numerical degree and an
exact finite real locus even for nonfree marked inputs and large written
indices.

The direct cardinality bound remains `(2m+1)^N`, and the acquired independent
dual measurements need not have inexpensive compatible integer lifts.
No quasipolynomial minimum-energy readout, useful small-separator guarantee,
or uniform exact-SVP conclusion follows from this certificate alone.
