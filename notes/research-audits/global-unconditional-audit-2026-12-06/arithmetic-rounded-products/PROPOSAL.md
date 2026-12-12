# General arithmetic-rounded sparse-product processor: proposal

Design only. No new fixture construction, acquisition or benchmark has run.
Input is only `(G,J,n)`, with dyadic ring degree n>=2 and ordinary dimension
2n. Return an exact minimum and witness only with a complete certificate;
otherwise return UNKNOWN with a verified incumbent and durable work records.
This is not a claim of an unrestricted quasipolynomial SVP algorithm.

## Smallest reusable improvements

1. Generalize field arithmetic and orbit charts from degree four to
   Q[X]/(X^n+1). Validate positive integral G, integral J, J^n=-I and
   J^T G J=G. Compute the input energy content BEFORE setting the cap.
   Rational metrics first have their common denominator cleared and retained.
2. Generalize binary Gaussian column elimination to a Gaussian module basis
   in dimension n/2. A covector image I=ell(L) is acquired from the ACTUAL
   rational chart lattice. Its Gaussian basis determinant g generates the
   relative ideal norm. Save exact generators and column operations; verify
   the realified integer lattices independently by inclusion and index.
   No principal-ideal oracle over E or freeness of L is assumed.
3. For TWO homogeneous forms the exact product value ideal is I1*I2:
   two proper homogeneous residue hyperplanes never cover the residue
   module, including over F2. Therefore g=g1*g2 is the full primitive
   Gaussian divisor. No physical simplex or local residue scan is needed.
   This is a specialization of the existing mixed-value-ideal theorem.
4. Generate two metric-orthogonal flags and a small input-derived dictionary.
   Orthogonal factors use the local constant A/4. For other pairs put
   A=eta_aa*eta_bb and b=|eta_ab|². Each rational s>0 supplies

       C_s=((1+s)A+(1+1/s)b)/4,

   since 2sqrt(A*b)<=s*A+b/s. Try the fixed s values 1/4,1/2,1,2,4,
   compare their exact relative norms and divide by |g1*g2|². Every attempt
   is charged. This needs neither numerical square roots nor real QE.
5. Passing products give explicit field kernels. Intersect each with the
   ORIGINAL integer module, preserving finite-index conditions. Verify its
   action and original Gram. Apply unary determinant/energy-grid bounds,
   then a separately budgeted exact unary fallback if needed. An unfinished
   child or declined hypothesis is not an exclusion.

The mathematics of value ideals, energy grids, local corrections and unary
search already exists. The new work is a general marked-input implementation
and complete certificate/readout composition across arbitrary charts.

## Code reuse and boundaries

- `dual-gram-relation-acquisition/arithmetic.py` has dimension-independent
  rational Gram-LLL; its field consumers are degree-four-only.
- `gaussian-binary-reduction/solver.py` has exact Gaussian Euclidean/Bezout
  arithmetic and two-row module elimination. Generalize elimination to
  `(n/2) by (2n)` image-generator matrices in new files, preserving the source.
- `public-line-cone/gp_exact_search.py` has verified integer-Gram LLL and exact
  rational square-completion search, with a valid incumbent on timeout. Reuse
  only the core for unary children under explicit node/time caps, never an
  archived optimizer main.
- Reuse prior atomic checkpoint patterns and rational-kernel saturation
  identities. Do not silently generalize or rerun the old degree-four bank,
  simplex or RANSAC fitting panel.

The rational orbit chart need not be unimodular. Both image ideals and kernel
children must retain its exact finite-index arithmetic.

## Fixed proposed hypothesis schedule

Attempt metric LLL for five seconds. Retain the identity or last verified
unimodular checkpoint on interruption; reduction completeness and basis
validity are separate fields. Continue from that valid basis. Select its
first independent scalar orbits as a rational E-chart. Retain the least-energy original-coordinate
basis vector. With energy content g and attained energy U, set B=U-g.

Use e0,e1 and e0-u*e1 for u in {1,-1,i,-i,zeta,-zeta}. Test these eight
single norm rays, then both orthogonal flags. Test eight distinct dictionary
pairs sampled without replacement with seed2026120709 plus case index.
Exact projective duplicates are recorded/deduplicated. All misses, image
caches and local-bound attempts are counted. No uniform success mass is
assumed. This is a finite hypothesis-and-certify schedule.

For every tested orthogonal pair also record the fixed Fock powers r=1,2,4:
kappa_r=kappa_sharp^r*(4^r/binomial(2r,r))^(n/2). These are diagnostics,
not replacements for the stronger direct pointwise bound. The primitive
Gaussian divisor is simply powered. The archived repaired graph flag at
rounded cap4 has scores2,16/9,1024/1225; only the last passes, whereas
inherited powers fail. The fresh input-only GP reduction can choose a
different chart; its actual flags are reported without this equality being
required. No global tensor is materialized.

At the first passing cover, acquire ALL children. Try determinant/grid
exclusions, then budgeted exact unary solving. If every child resolves,
combine their results with the incumbent. Otherwise return UNKNOWN with the
best attaining witness. No recursive conductor descent or uncharged retry.

## Proposed fixed panel

Let S_n be the signed cyclic coefficient action and

    K_n = [[3I+S_n+S_n^T, I], [I, 2I]].

This is positive definite: its first diagonal block has eigenvalues strictly
above one, so eliminating 2I leaves a positive Schur complement. It is an
integral metric preserved by diag(S_n,S_n).

| Case | Ring degree | Construction and purpose |
|---|---:|---|
| Regression | 4 | Archived dense graph repaired by rounding; G,J only |
| Coupled free metric | 8 | R² with K_8; moderate field-dependent coupling |
| Fresh dense graph | 8 | Q=4, H=[2,1,-1,0,1,2,0,-1], canonical ambient metric |
| Fresh coupled dense graph | 16 | Q=8, H_j=((5j+3) mod7)-3, ambient K_16 |
| Finite-index coupled module | 8 | P_17 direct-sum R, P_17=(17,X-3), ambient K_8 |
| Finite-index larger conductor | 16 | P_97 direct-sum R, P_97=(97,X-28), ambient diag(I,4I) |
| Nonfree unequal summands | 32 | U193 direct-sum R with metric diag(G_U,8I) |
| Nonfree unimodular negative control | 32 | U193 direct-sum U193, canonical direct-sum metric |

Graph basis is [[I,0],[M_H,QI]]. Prime-ideal bases come from public evaluation
congruences, not SVP. Here U193=P193/bar(P193), NOT the integral prime P193.
Use exactly `generic-unitary-theta/main_fixtures.json`, fixture0, its rational
basis of denominator193. Its archived validation verifies an integral Gram
with determinant ONE; the index193 is Norm(U193 intersect R), not covolume.
Recompute that determinant before any unimodular-control claim. Strip shells,
minima, witnesses and expected indices from solver inputs.

The ordinary class of U193 has exact order17, independently of the polarized
class argument. Thus U193 direct-sum R and U193 direct-sum U193 are nonfree
by their nontrivial Steinitz classes. A finite-index fixture is not described
as nonfree merely because its displayed basis has nonunit determinant.

Subject to the recomputed determinant-one validation, the final control has
a scoped obstruction at caps>=2. Primitive single-ray constants are at least
one for a unimodular rank-two metric. The optimal continuous two-factor
constant is at least 4^(-n/2) times their product. Since two forms have no
extra mixed value divisor, no such strict pair test passes at cap two. This
does not obstruct combinations, conditioning or higher products.

Add separate cheap API controls: a zero work budget retains a valid original
basis witness and returns UNKNOWN; an invalid action is rejected. They are
not successful lattice instances. No fixture or seed is tuned after sealing.

## Proposed budgets and independent checks

45 seconds per main case including imports and serialization; 5 seconds for
LLL preparation; at most two unary calls of5 seconds and25,000 nodes each
inside that same case cap. A100,000 Gaussian-division cap returns UNKNOWN
atomically with the current witness. Separate independent checking gets90
seconds; aggregate480 seconds. Review these limits before any construction
or execution. Every GP descendant must be covered by the process deadlines.

The checker independently verifies original G,J and witnesses; LLL
unimodularity/conditions; rational charts and field Grams; image-lattice
inclusion/index and Gaussian determinants; primitive divisors and local
constants; saturated child bases/actions/Grams; determinant/grid claims and
exact unary completion evidence. The product front end has no numerical-B
scan. The fallback reports actual nodes and incomplete status and is not
advertised as quasipolynomial in conductor.

References: [image-ray normalization](../PROJECTIVE_NORM_RANSAC_AUDIT.md),
[mixed product values](../MIXED_PRODUCT_VALUE_IDEAL_NORMALIZATION.md),
[pointwise corrections](../HOLOMORPHIC_MIXED_PRODUCT_CAPTURE.md),
[energy rounding](../INCREMENTAL_ENERGY_AND_ORBIT_CERTIFICATES.md),
[completed graph repair](../ENERGY_ROUNDED_MIXED_PAIR_GRAPH_REPAIR.md),
[ordinary order17 and Gram determinant provenance](../EXPLICIT_DEGREE32_DESCENT_OBSTRUCTION.md),
and [frozen unitary-basis validation](../../../../code/research-audits/global-unconditional-audit-2026-12-06/generic-unitary-theta/run_20261206T224233_268962Z/archived_n32.json).
