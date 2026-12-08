# Exact gluing for a short full dual frame

This is a scoped audit and composition of existing operations. The global interval frame supplies polynomial numerical widths; it does not make proper-subset images determine full compatibility. Conversely full compatibility itself is inexpensive to acquire. The distinction is between acquiring the exact joint linear image and minimizing its quadratic energy in the interval box. No experiment, candidate arithmetic or frozen file was used.

The relevant antecedents are [PRIMITIVE_PAIRED_FRAMES.md](../../PRIMITIVE_PAIRED_FRAMES.md), including its exact local-window HNF/rank tests, [ABELIAN_SEPARATOR_RECOVERY.md](../../ABELIAN_SEPARATOR_RECOVERY.md), and the independent-proper-marginal construction in [JOINT_NORM_RESATURATION_BOUNDARY.md](JOINT_NORM_RESATURATION_BOUNDARY.md). The direct linear example below uses the same elementary coordinate-plus-sum mechanism; it is not claimed as a new marginal phenomenon.

## Full image: a saturated direct summand, with explicit energy

Write the original lattice in integer coordinates and stack a complete integral dual generating frame into `A in Z^(M x N)`. The rows generate Z^N, so HNF acquires an integer matrix U with

    U A=I_N.

The full measurement image is exactly

    Lambda=A Z^N={y in Z^M : A U y=y}.                  (1)

Indeed the reverse inclusion reconstructs the actual integer word `x=Uy`. Thus Lambda is a saturated direct summand of Z^M; there is no hidden finite-index quotient in this FULL image. A quotient or projected image can still have torsion. On (1) the original energy is exactly

    q(x)=(Uy)^T G(Uy).                                  (2)

Acquiring U, the equations and the energy costs polynomial written-bit work. This applies unchanged to nonprincipal modules and arbitrary invariant metrics. Grouping readings into K-linear blocks does not change the argument: use original integer coordinates for every block, retain the full image HNF, and do not assume that an O_K-module is free.

This already prices complete joint arithmetic. Replacing it by pairwise tests is an additional structural assertion, not a necessary way to avoid computing the full image.

## An exact, checkable small-bag compiler

Supply a list of bags B covering ALL M reading coordinates and a junction tree satisfying running intersection. Let `Lambda_B=projection_B(Lambda)` be their actual image lattices. Acquire

    Gamma={y in Z^M : projection_B(y) in Lambda_B for every bag B}.

Integer kernels and HNF intersections compute Gamma in polynomial work in the total written bag data. Compare it with Lambda by exact HNF. This is the general form of the existing local-window completeness test; a separator cannot merely assume this equality.

Next seek rational symmetric bag matrices Q_B satisfying

    sum_B A_B^T Q_B A_B=G.                              (3)

This is an exact rational linear system, so for the proposed bags it can be solved or refused in polynomial written-bit cost. It suffices to reproduce energy on the actual image; a dense ambient representation of (2) need not itself have the chosen sparsity.

If both tests pass, minimize `sum_B y_B^T Q_B y_B` by ordinary min-plus junction-tree dynamic programming over the acquired integer intervals. Enforce bag-image membership locally, retain equality on overlaps, and retain a nonzero flag. There is no need to enumerate energy grades or call a projected-fiber optimizer. Bag costs need not be positive: the finite dynamic program is exact provided it uses no unjustified partial-energy pruning.

With maximum bag size b, polynomial interval width m, and a charged number of bags, the work is `(2m+1)^O(b)` times polynomial written-bit cost. Thus b polylogarithmic gives a quasipolynomial exact readout. Every original minimum is inside the interval box, and (1) plus the nonzero flag ensures every accepted assignment is an original nonzero word. The unknown part is acquiring a passing small-bag arrangement uniformly. The compiler is a verification-and-readout criterion, not a uniform separator theorem or a replacement for the earlier separator literature.

## Proper block images need not determine global compatibility

Let `E=Q(zeta_(4h))`, choose dyadic `t|h`, put `f=h/t>=2`, and take `K=Q(zeta^f)`. In the canonical unary lattice

    O_E=direct_sum_(j=0)^(f-1) O_K zeta^j,
    z=sum_j x_j zeta^j,

use the f K-coordinate readings and one additional reading

    x_0,...,x_(f-1),       s=sum_j x_j.                  (4)

Every proper subset has its full product O_K-image. If s is retained, use an omitted coordinate to attain it; this is an integral determinant-one coordinate change. But the complete image has the relation `s=sum_j x_j`.

In power-basis integer coordinates, (4) uses `N+2t<=2N` rows, generates the entire dual, and has row norms at most sqrt(f). The standard cyclotomic marking is integral and isometric. Thus it satisfies the structural shortness and full-generation premises; this is not a failure caused by a missing dual generator or a non-marked source.

Even affordable local witnesses do not glue automatically. Prescribe every coordinate reading to be 1 and s to be f+1. Omitting s is realized by the all-one word, of energy f. For any proper subset retaining s, put 2 in one omitted coordinate and 1 elsewhere; its energy is f+3 and it attains that subset. The full tuple has no lift. The incumbent cap f+3 is attained, and the frame's normalized widths remain polynomial. This is an easy canonical family and is not asserted to be the forced output of a particular frame-acquisition algorithm.

The same arithmetic example works on `I=mathfrak a O_E=direct_sum mathfrak a zeta^j` for any fixed O_K-ideal mathfrak a, with every proper image `mathfrak a^S`. Replace 1 by any fixed nonzero v in mathfrak a and scale the displayed energies by its K-energy. If mathfrak a is a nonprincipal ideal of odd class order, its extension through the dyadic degree f stays nonprincipal: principality would force `mathfrak a^f` principal by relative norm. For fixed such a source, the integer-coordinate frame and metric have the same polynomial-in-f width behavior. No principal-generator oracle is used.

## The marking can repair the example; it does not prove uniform repair

The example does not survive arbitrary enlargement of the dictionary. Put `w=zeta^f`. Its particular sum reading satisfies

    s(Jz)-s(z)=(w-1)x_(f-1).

All translates give three-reading local relations. Summing through f shifts and using `J^f=w` recovers the global sum relation. Auxiliary prefix sums give another elementary repair. Thus the example refutes direct inference from proper images of the FIXED dictionary, not orbit closure, transformed readings, or a small-separator algorithm.

For general acquired frames, (1) always supplies the correct arithmetic relation at polynomial bit cost. The existing paired-frame/window operations can test whether translated local relations are complete, and the criterion (3) can test a compatible local energy presentation. A uniform bound on a successful arrangement, its joint state width, or another structured minimization operation remains unproved.
