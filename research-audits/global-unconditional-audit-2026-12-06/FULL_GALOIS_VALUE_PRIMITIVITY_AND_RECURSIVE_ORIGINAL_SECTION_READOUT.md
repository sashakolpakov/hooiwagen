# Full Galois value primitivity and recursive original-section readout

Analytical companion, 10 December 2026. The full degree-one Galois bank removes a concrete saturation issue: every original minimum generates a primitive marked line in its ACTUAL joint value lattice. A proper field section also has a complete recursive original-word reader, with an explicit original-height reset; it need not first contract to a binary equation. What remains is selection of a minimum-retaining integral metric or section. The existence of a target-dependent metric is proved below and is not presented as an acquisition algorithm. No mathematical execution is claimed.

## 1. The actual full Galois lattice is acquired directly

Let K=Q(zeta_(2n)), R=Z[zeta], n>=4 dyadic, and let I be a nonzero fractional R-ideal with an actual ordinary Z-basis e_1,...,e_n. Use ALL automorphisms sigma in Gal(K/Q), including conjugation, and put

    g(x)=(sigma(x))_sigma,   E=(sigma(e_j))_(sigma,j).

The embedding matrix E is nonsingular over K. If x=sum_j z_j e_j with z in Z^n, then g(x)=Ez. Consequently the exact joint value lattice and its field-valued linear coefficient dual are

    Gamma=span_R{g(x):x in I}=E R^n,
    Gamma^vee={c in K^n:c^t Gamma subset R}=E^(-t)R^n.       (1)

Every column of E is an actual source value. The n columns form an R-basis, and their n scalar power-basis translates form an ordinary basis of Gamma. Field arithmetic, inversion and ordinary normal forms acquire all these data with polynomial n and original bit cost. There is no calibration sampling, prime factorization, ideal principalization or replacement of Gamma by directsum_sigma sigma(I).

The latter direct ideal module is an overmodule of Gamma and can have different saturation. At an odd unramified prime, rational primitivity of x implies that some place above the prime has valuation zero in (x)I^(-1), so the full Galois coordinate content in that overmodule vanishes at each odd place. At the unique dyadic place, rational primitivity only implies a relative valuation in {0,...,n-1}. These observations are correct but are unnecessary for saturation inside the ACTUAL Gamma.

## 2. Primitive original words give saturated marked lines

An original nonzero minimum for ANY positive rational metric on I is primitive as an ordinary lattice word: x in pI for a rational prime p would give x/p in I with strictly smaller squared norm. Thus its coordinates z have gcd_Z(z_1,...,z_n)=1. Bezout supplies an integer row a with a z=1. The R-linear functional a E^(-1) on Gamma takes g(x) to one and splits the inclusion Rg(x) in Gamma. Equivalently,

    Gamma intersect K g(x)=R g(x).                          (2)

This is exact global saturation, including the dyadic prime. No valuation stratum is needed. Bezout here proves the statement about the unknown target; the algorithm for acquiring Gamma does not use that target or its Bezout row.

The same statement holds for every ordinary lattice L with basis b_1,...,b_d, without any original ring action. Introduce the artificial marked value lattice Gamma_L=R tensor_Z L, identified with R^d, and map an original word sum z_j b_j to its integer coordinate vector z. Its actual R-value span is all R^d. Every primitive original word gives a saturated R-line. The artificial mark acts on the R factor and is acquired independently of the original metric or symmetries.

## 3. A proper field section gives a genuine original rank drop

For the Galois chart let W be a supplied proper K-subspace of K^n of K-dimension k. Acquire

    M={z in Z^n:Ez in W},   L_W=sum_j M_j e_j.               (3)

Expanding the K-linear equations in a rational field basis and applying integer normal forms computes the actual lattice and all original lifts. Its ordinary rank is at most k: Q-independent rational vectors are K-independent, since some rational minor is nonzero. Thus properness gives a strict original rank decrease, not merely a change of tensor coordinates. The same proof applies to W in K^d for the artificial value lattice of an arbitrary ordinary source.

If W retains an original minimum, so does L_W. A small k allows the already priced exact low-rank original SVP immediately. More generally, a supplier applicable to every resulting ordinary source can be called recursively. At each call it need only acquire a PROPER field section retaining a minimum of that current source. Such a minimum is also an original minimum along the successful path. The original cyclotomic mark need not survive (3): the next call uses the always available artificial R factor. Choose this artificial field once with degree n polynomial in the initial ordinary rank N; its value lattice then has ordinary rank at most nN. After at most the initial ordinary rank N minus one strict drops, the remaining rank-one lattice gives its two least nonzero words directly. Empty sections are failure branches, not empty-source certificates unless the supplier has such a contract.

## 4. Original-metric LLL reset prevents iterated height growth

Keep the initial ordinary basis and positive rational Gram G_0 fixed. Acquire a nonzero incumbent word and its squared norm B>0; it retains the original minimum. After each rational section and exact integer intersection, run exact size-reduced LLL with Lovasz parameter 3/4 on that ACTUAL lattice in the ORIGINAL metric. Let b_1,...,b_d be the resulting basis, a_i=||b_i^*||^2 its Gram--Schmidt squared lengths, and j the LAST index with a_j<=B. Retain the prefix b_1,...,b_j. If there is no such index, the lattice has no nonzero word of squared norm <=B.

Indeed a vector outside the retained prefix has a last nonzero integer coefficient at an index i>j, so its squared norm is at least a_i>B. Thus all cap words survive. The LLL inequalities give a_l<=2^(j-l)a_j for l<=j, and size reduction gives

    q_orig(b_i)=a_i+sum_(l<i) mu_(i,l)^2 a_l
             <=2^(N+1)B,        i<=j.                       (4)

Here q_orig denotes the ORIGINAL submitted squared metric, not a newly normalized tensor form. If c_i is the column of original integer coordinates of b_i, Cauchy in G_0 gives (c_i)_t^2<=[2^(N+1)B](G_0^(-1))_(t,t). Hence every next-stage basis has bit height bounded by a fixed polynomial in N, the INITIAL Gram height and log(2+B+B^(-1)), independently of the preceding section's coefficients. Its restricted Gram and original-coordinate map have the same bound. Each prefix is primitive in the actual intersection; no ambient saturation is substituted.

Normal forms and LLL are polynomial in the current written section data, and the reset bounds the NEXT supplier input against the initial data anew. Suppose each supplier/Part1 call has general quasipolynomial numerical size and a fixed polynomial exponent on its submitted original height, including its output and failure budget. Then at most N calls, their normal forms, and these resets have the same type of total bound; the original-height exponent is not composed N times. All temporary output sizes are paid before resetting. A finite branching supplier instead pays its entire actual tree. Allocate an explicit summable error budget; an incomplete quantum section may omit the minimum and is not a recognized correctness event.

## 5. Exact metric-completion target

In the artificial coordinates of a current ordinary source of rank d, a candidate is a positive K-Hermitian form whose normalized-trace Gram is integral on R^d. Its actual integral content and full determinant are computed exactly. The Part1 unimodular-core theorem supplies a proper section when its normalized determinant is greater than one and a protected primitive z has local-energy product strictly below two after primitive normalization. The original-word reader is now Sections3--4, so a small field-rank section is not an additional requirement.

There is no existential integrality obstruction for an individual primitive target. Given z, complete it by integer normal forms to a unimodular matrix U in GL_d(Z) with first column z. For d>=2 define

    B_z=U^(-t) diag(1,2,...,2) U^(-1).                      (5)

This positive integral form is primitive, has determinant 2^(d-1)>1 and gives z squared norm one at every complex place. Its marked unimodular core is exactly Rz: in the U coordinates the complement is a direct sum of copies of the integral lattice (R,2q_R), which has no unimodular summand. Bezout/completion and determinant bounds give polynomial coefficient heights in d and the written height of z; the original cap and G_0^(-1) bound that height. Thus a suitable target-dependent metric exists at polynomial original height on every input.

Equation (5) does NOT acquire that metric without z. Choosing the natural scalar extension of an original integral Gram G instead gives orbit coefficient z^tGz and product (z^tGz)^m. When G is unimodular the whole extended lattice is unimodular and its Part1 core is the whole space. These are exact computations for these two metric choices, not a restriction on other source-dependent integral metrics. The remaining constructive selection task is precise: acquire, without the minimum, one integral Hermitian metric whose proper unimodular core retains a minimum, or a paid finite covering family of such metrics. Saturation, full-tap arithmetic and recursive original recovery are supplied above.

The nonsingular embedding chart is already explicit in [AFFINE_IDEAL_COSET_CHARACTER_VALUE_ACQUISITION](AFFINE_IDEAL_COSET_CHARACTER_VALUE_ACQUISITION.md), Section2, read in full here; the degree-one case gives (1) directly without its more general local algorithm. [PRIMITIVE_UNARY_QUADRATIC_ORBIT_READOUT](PRIMITIVE_UNARY_QUADRATIC_ORBIT_READOUT.md), Sections1--4, separately proves primitivity and a supplied-moment reader for a special squared orbit; it is credited as a distinct predecessor, not a source of the unknown metric in (5). The current Part1 core source is [integral-value Part 1 sections](INTEGRAL_VALUE_METRICS_AND_PART_ONE_UNIMODULAR_TENSOR_SECTIONS.md) (reviewed private source), SHA256 aac4507d89d33e8b924080b5f895873eee39264353bcef4b137b9bbb2c326352. The original-metric reset was developed independently by root and the author. The cited predecessor proofs are unchanged.

Reviewed private source: SHA256 `0cffbb0d06f51933247044b8852d58b3d5ce904785e1ca16758a45be017e8ecf`. This repository copy changes only publication metadata and citations. Historical private hashes identify the reviewed source bodies; linked published copies retain their recorded proof scope.
