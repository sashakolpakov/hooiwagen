# Power-value ideals and endpoint torsion in sparse binary banks

Analytical refinement, 10 December 2026. This supplements, without changing, the frozen sparse-bank corollary [sparse high degree perturbed binary banks](SPARSE_HIGH_DEGREE_PERTURBED_BINARY_BANKS.md), SHA256 `14eca9b96a5cdcda064cd8de7faeb3e212d523662a8288cd4f0e4f06f6b636f6`, and its parent [affine reading slices and perturbed semilinear binary banks](AFFINE_READING_SLICES_AND_PERTURBED_SEMILINEAR_BINARY_BANKS.md), SHA256 `d804fb9599a123b1bf382330a096f78bb21cf4b9ea37ce7d55871644079e962a`. The two observations are elementary consequences of ideal valuations and roots of unity. They refine arithmetic and readout costs; they supply no new passing family or all-input certificate.

## 1. Exact single-column power arithmetic

Let K be a number field, R its full ring of integers, and C=a+sum_i Z v_i a written ordinary affine source. Let L be a written Q-linear K-valued reading. Set

    J = span_R{L(x):x in C} = R L(a) + sum_i R L(v_i).

The equality follows by taking the value at a and the differences between the values at a+v_i and a. Thus J is acquired from a finite written list by ordinary ideal/module arithmetic, without enumerating source points or factoring ideals. If J=0, the reading is a source identity and the following finite-dual assertion is omitted. Assume J is a nonzero fractional ideal. For every integer h>=1,

    span_R{L(x)^h:x in C} = J^h,
    {c in K:c L(x)^h in R for all x in C} = J^(-h).             (1)

Indeed, for each nonzero prime ideal P, the minimum P-valuation among all nonzero L(x) is attained. In the displayed finite generating list, a generator with minimum valuation is either L(a) itself or L(v_i); in the latter case at least one of L(a) and L(a+v_i) has that minimum. Equivalently, discreteness and the lower bound supplied by J give attainment directly. Therefore the minimum valuation among the h-th powers is exactly h v_P(J). This is the P-valuation of J^h. Equality at all primes proves (1), also for fractional J. No prime factorization is an algorithmic premise of this proof.

The complete single-column R-valued dual can consequently be acquired by ideal powering and inversion. Repeated squaring is available, but written heights still grow with numerical h; no cost polynomial only in log h is asserted. All ideal bases and denominator transports use the original written field representation. In the dyadic setting of the parent, this is polynomial in the numerical degree and charged input heights. It is the same complete arithmetic as projecting the parent acquisition onto this one column.

Thus powering a KNOWN additive reading introduces no additional single-column divisibility beyond the power of its original value ideal. It can still improve a previously proved geometric bound, and coefficients in J^(-h) need not be h-th powers of coefficients in J^(-1). Formula (1) is not a statement about mixed-column congruences, arbitrary polynomial readings, a conditioned finite cap, or the full endpoint bank. In particular it does not infer failure of the existing calibrated powered control; it identifies that control's exact arithmetic.

## 2. Endpoint equations have at most 2n nonzero field-ratio branches

Now take the parent's dyadic K=Q(zeta_(2n)), whose root-of-unity group is the cyclic group of order 2n. The endpoint bank uses X^h and Y^h. For a written nonzero equation

    a X^h + b Y^h = 0,

consider original x!=0 and put lambda=Ax/x in K. If a and b are both nonzero, its ratio equation is

    lambda^h = -a/b.                                          (2)

If it has one K-root lambda_0, every other K-root is lambda_0 times an h-th root of unity in K, and every such product is again a root. Hence the number of K-roots is exactly gcd(h,2n), or zero if there is no K-root. In particular at most 2n original affine sections are required, independent of numerical h. This counts actual K-roots, not all roots over an algebraic closure.

If a=0 and b!=0, the sole ratio root is lambda=0. If b=0 and a!=0, there is no nonzero original solution. The zero polynomial is excluded. Once the roots are written, the parent's SAME-reading-fiber equation (gamma sigma-M_lambda)x=-b_a and original integer intersection still give rank-at-most-two affine CVP/SVP problems. All empty branches, nonzero checks, original cap, reading equalities and ties remain charged.

This improves only the number of actual field-ratio branches after root finding. The inherited number-field factorization/root-finding algorithm is still priced polynomially in numerical h and written coefficient/field height. No sparse polynomial factorization at a cost polynomial only in log h is assumed. A root exists in K only when the actual equation says so; torsion does not supply a useful root or a minimum-bearing branch.

These refinements leave the substantive selector problem unchanged: the sparse coefficient lattice and complete reader can be paid at their stated costs, while an input-derived passing relation on a minimum-containing reference remains to be established. The frozen parent, sparse corollary and calibrated control are unchanged.

Provenance: the reviewed private precursor has SHA256 `f336ee141aecd04a6dd0d7ce7988cd9deb05bd908ac65a424f4b0bd4c2b57c34`. This repository copy changes only publication metadata and citations. Hashes attached to private predecessors identify those reviewed snapshots; linked repository copies may include their recorded metadata or scope clarifications.
