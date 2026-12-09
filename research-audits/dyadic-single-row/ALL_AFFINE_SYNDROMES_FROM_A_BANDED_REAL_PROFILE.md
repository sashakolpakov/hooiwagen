# All affine syndromes from a banded real profile

Alexander Kolpakov

Let n≥4 be a power of two, d=n/2, K=Q(ζ) with ζ of order 2n, R=Z[ζ], and P=(p,ζ−a) at a written prime with a of order 2n modulo p. In the power basis use q(z)=Σz_j². The following test acquires a positive real profile from p and a and uses it to solve the whole affine closest-word problem for any requested residue z(a)=v. In particular it minimizes over all values of the first physical coefficient at the fixed pole v=(1−a)⁻¹. The same computation handles a puncture at zero. [Single-window readout](PHYSICAL_COEFFICIENT_WINDOWS_ON_A_SAMPLED_AFFINE_POLE.md) · [Truncated polynomial kernels](TRUNCATED_POLYNOMIAL_KERNELS_AT_A_SPLIT_PRIME.md) · [Earlier small-cofactor scalar trellis](STOPPING_THE_SCALAR_SEARCH_ON_AN_INVERSE_SPLIT_PRIME.md)

## Input acquisition

Put t=ζ+ζ⁻¹ and F=Q(t). Fix an integer k with 1≤k<d, integer M≥1 and rational C≥1. The target is a nonzero g∈P such that

    m=[P:gR]≤M,   h=g·bar(g) has lags in {0,±1,…,±k},
    D²=h₀(h⁻¹)₀≤C².

The subscript zero denotes the constant power-basis coefficient, equal to normalized trace. Thus h₀=q(g). The support constraint applies to the autocorrelation h. Once a generator passes the original ideal and metric checks, optimization on its cosets is exact.

Use the coefficient-Euclidean lattice of integer combinations of 1 and ζʲ+ζ⁻ʲ for 1≤j≤k whose evaluation at a is zero modulo p. Its ordinary rank is k+1 and it is computed by HNF. Every nonzero u in it has a nonzero integral norm in F divisible by p. Normalized Parseval and AM–GM thus give ||u||≥p^(1/d). Conversely N_F h=pm, and AM–GM on h⁻¹ gives h₀≤C²(pm)^(1/d). Positivity bounds every Fourier coefficient of h by h₀. Thus all targets lie in the centered ball of radius sqrt(1+2k) C²(pM)^(1/d).

Enumerate this entire low-rank ball in an LLL basis. At ordinary dimension l=k+1 the first Gram–Schmidt length is at least p^(1/d), and each later length is at least 2^(−(l−1)/2)p^(1/d). Descending through the basis therefore costs at most 2^O(l²)(1+sqrt(1+2k) C²M^(1/d))^l poly(n,β), including all rejected prefixes. Squared bounds can be rounded outward by a factor at most two and then verified exactly. Here β includes the original written input and budgets. This projected real-lattice bound works at every prime height and for any named set of k signed lag pairs. One may try n^k supports when k=O(log n). For the finite-range optimization below, the numeric lag range or the width of a supplied decomposition of the associated interaction graph also enters the price.

For each enumerated h test total positivity, N_F h=pm with integer 1≤m≤M, and h₀(h⁻¹)₀≤C². Form H₁=(h)/(P·bar P), rejecting a nonintegral quotient. Its norm in K is m². Enumerate integral ideals A dividing H₁, keeping NA=m and A·bar A=H₁. The rational norm can be trial-factored through M². There are at most m² formal ideal divisors since the product of 1+v over positive prime-ideal exponents v is at most NH₁. At an odd divisor ℓ, polynomial factoring modulo ℓ and HNF cost polynomial in numerical ℓ and the written input. There is only one ramified dyadic prime. Deterministic prescribed generation on PA with norm equation g·bar g=h gives a generator or rejects this allocation. Verify both the ideal and norm on the original data. All solutions for the same h and the same PA differ by roots of unity, so one suffices. [Prescribed generation in the affine-pole setting](POLYNOMIAL_NORMALIZED_MINIMA_AT_THE_AFFINE_POLE.md)

The total acquisition cost multiplies the lattice enumeration bound by poly(M,n,β). With k=O(log n), C=n^O(1) and M=exp(O(log² n)), it is strict quasipolynomial times a polynomial in the written input length. If every trial fails, no generator satisfying these budgets exists. This method needs no assumption about the phase or ordinary support of g.

## Minimum, count and witnesses on a whole affine query

For a specified residue v choose an integral representative z₀. Enumerate the m cosets z_i+gR of z₀+P via Smith form for gR⊂P. In each coset put z=z_i+gu. For an upper radius R₀ on physical length, every affordable u_j satisfies

    |u_j+(z_i/g)_j| ≤ R₀ sqrt((h⁻¹)₀).

This follows from Cauchy–Schwarz on row j of multiplication by 1/g, whose squared Euclidean norm is (h⁻¹)₀. For the homogeneous nonzero minimum use R₀=√h₀ from g. For an arbitrary affine minimum consider independent unbiased rounding of the coordinates of −z₀/g to the adjacent integers. The errors have mean zero and variance at most 1/4, so their expected physical grade is at most tr(mult h)/4=n h₀/4. This gives a deterministic radius √(n h₀)/2. An explicit witness can also be obtained by fixing the rounding outcomes successively to minimize the remaining conditional expectation. Thus at most 2+√n D integer choices per coordinate suffice at any affine target. For a supplied smaller cap use its own radius and allow an empty answer. All interval endpoints follow by exact rational squared comparisons, irrespective of the absolute size of the offset.

Expanding q(z_i+gu) leaves constant and unary terms depending on z_i, and the quadratic interaction matrix for multiplication by h. Its only off-diagonal lags have circular distance at most k. Cross-boundary signs follow from ζⁿ=−1. Fix the initial k symbols of u, process successive symbols retaining the last k, and charge each pair once, including edges to the fixed initial symbols. Keep the least cost and number of ways at each state with attaining predecessor pointers. Individual edge costs can be negative, so no partial-cost cutoff is used. To exclude zero on the coset containing it, maintain a boolean for a difference from u=−z_i/g. Compare terminal costs across the cosets, verify returned witnesses in the original syndrome and metric, and recover all ties by backtracking. The counts have polynomial bit length in n and log(2+nD). Work is m(2+√n D)^(2k+1) poly(n,β) plus output, for both successful and empty-cap queries.

The computation finds raw prime-metric minima. Passing to a source minimum uses its compiler's grade gap and flag conditions. No equality of raw and source multiplicities is assumed. This solves the physical minimization even if the uniform Gram–Schmidt separation test for the individual windows fails. The input test need not succeed on a general prime. [Fixed affine pole and original flag](FIXED_AFFINE_SYNDROME_ON_ONE_SPLIT_PRIME.md)

## Exact dense-phase example

For n=16 take p=298908699194237921 and a=69096995041492749. At k=1 the real evaluation kernel contains h=263−130t, with N_F h=p. Ordinary planar Gauss reduction for integer pairs (A,B) with A+B(a+a⁻¹)=0 modulo p finds (263,−130) up to sign. Indeed its length is below √p, and two independent pairs of no greater length would have determinant less than p. The pair is primitive. PARI/GP checked primality and order 32 and returned a generator with ascending coefficients

    (−3,1,−4,−1,−4,6,3,−4,−2,7,−7,2,−1,0,4,−6).

Direct negacyclic multiplication gives g·bar g=263−130(ζ+ζ⁻¹). Its generator norm N_K g is p, g(a)=0, and D²=1662957084012882121/298908699194237921<9. Thus M=1 and C=3 suffice.

A separate rational range-one dynamic program through squared cap 263 gave homogeneous minimum 263 with 32 ties and the unique pole word

    (−1,−2,−6,0,3,−1,−3,4,−3,−1,−2,−2,2,−4,−1,−2)

of squared length 119. Substitution gives (1−a)z(a)=1 mod p. To reproduce the calculation use z_i=r as a constant, with r=0 or the centered inverse of 1−a, and compute the intervals above in rational arithmetic. Charge 263u_j²+2r·(bar g)_j u_j and −260u_{j−1}u_j for interior edges, with +260u_{15}u₀ at the wrap; add the constant r². Counts sum over disjoint assignments. This g occupies 15 of the 16 coordinates, as does every generator with this h in the same ideal. Other unit associates can have different autocorrelations. The example gives a strict pole with the whole search acquired from the written prime.

There is also a short independent verification in the original ring. Write π=1−ζ. Here h=3+130π·bar π, so q(gu)=3q(u)+130q(πu). Every nonzero πu has positive even coefficient grade, giving the lower bound 263 with equality exactly for signed roots u. For a pole word put πz−1=gy. Its integrality forces y to be odd modulo π since g is a dyadic unit. Moreover q(gy/π)≥130q(y). Through grade 263 the triangle inequality with q(1/π)=4 gives q(y)≤(√263+2)²/130<3. Its grade is odd, hence y is one of the 32 signed roots. Exact enumeration of (1+gζʲ)/π, 0≤j<32, gives its sole minimum 119 at j=30 and next grade 122. This cross-check uses neither the coordinate intervals nor their dynamic program.

## Correcting the pole at every embedding

A different stopping test applies just to the homogeneous and fixed-pole queries. It has no restriction on the lags of h. Suppose g is verified with (g)=PA, m=NA, h=g·bar g and H=h₀. Fix a budget K₀≥1 in quarter-integer steps. Test a nonzero b∈πR for the inequalities

    (√H+√n/2)² |σb|² ≤ K₀ σh   at every embedding σ,
    m^(4K₀) < 2^n.                                               (1)

Taking b=π compares h directly to π·bar π. Both signs and the strict denominator cut in (1) are tested in exact arithmetic. Here 4K₀ is an integer, so the second test uses a polynomial-bit integer power at the stated budget. Averaging the first inequalities gives q(b)≤K₀. Thus a complete bank of candidates b costs (2n+1)^floor(K₀) trials. The cost is strict quasipolynomial at K₀=O(log n).

Set ω=0 for the punctured homogeneous problem and ω=1 for the pole. For every legal z of squared length ≤H, the field element y=b(z−ω/π)/g lies in A⁻¹ because b/π is integral and πz−ω∈P. The squared length of ω/π is at most n/4. Consequently q(y)≤K₀ by (1) and the triangle inequality. Its denominator ideal contains A. If m=1 then y is integral directly; otherwise a nonintegral y would have denominator norm at most m, in contradiction to (1) by the [sharp denominator-energy theorem](../../SHARP_DENOMINATOR_ENERGY_GAP.md).

Enumerate every integer y through K₀ and form z=ω/π+(g/b)y in the field. Test integrality, the actual original congruence and squared cap, and exclude zero on the homogeneous query. Division is in K even when b is not invertible at the reading prime. For b=π and odd m, g is a dyadic unit and a passing pole numerator 1+gy requires y to be odd modulo π. For b=π and even m it cannot be integral for any integral y. In every case the original-coordinate tests enforce all local and global conditions. The list gives every homogeneous minimum because g itself attains H. It gives every strict pole minimum and captures ties at equality with the homogeneous minimum. If it finds no pole through H, it certifies no strict pole and supplies no raw pole minimum above H. A failed test in (1) supplies no minimum claim. The banded-profile DP above separately computes unrestricted affine minima.

There is a second way to acquire g when its phase and autocorrelation are both unknown. Enumerate all integral A with NA≤M and all the short b above. This costs poly(M,n,β) times the size of the b-bank. For a fixed numerical norm m factor it by trial division. The dyadic prime ideal is unique. At an odd rational prime ℓ all residue degrees f agree, and each prime-ideal norm ℓ^f≥2n+1. If v_ℓ(m)=f j there are at most n^j≤(ℓ^f)^j allocations, and if f does not divide the exponent there are none. Thus for each m the number of formal ideals is at most m. All are constructed by finite-field factoring and HNF at the stated numerical cost.

Write GM(h)=(pm)^(2/n). On PA and on the fractional ideal (b)/(PA), respectively, invoke the complete homogeneous unary list at normalized squared radius 5/2. The possible normalized squared grades of g and of b/g obey

    [q(g)/GM(h)] [q(b/g)·GM(h)/|N_K b|^(2/n)]
        ≤ K₀ / |N_K b|^(2/n).

Indeed the pointwise bound in (1) gives q(b/g)≤K₀/(√H+√n/2)². Hence when K₀≤(25/4)|N_K b|^(2/n), at least one list contains the required word on a successful oracle call. In particular K₀≤25/4 suffices for every integral nonzero b. A word from the second list gives the trial g by exact division. Recheck (g)=PA, its profile, and (1) before the finite sparse search. Spurious outputs and failed trials do not certify a minimum. At M=exp(O(log² n)) and K₀=O(log n) the entire supplier, including rejected calls and standard amplification across the finite bank, costs bounded-error quantum 2^O(log² n) poly(β). A list error can result in a miss; a reported optimization remains correct by (1) and the direct enumeration. The deterministic banded-profile supplier can use (1) without these quantum calls. [Complete homogeneous unary list](FROBENIUS_TRACE_AND_PROJECTIVE_SHORTEST_WORDS.md)

The corrected-pole test also has an absolute scale limit. The normalized grade of b/g on its own principal ideal is at least one by AM–GM. The same product inequality therefore gives μ(P)/p^(2/n)≤m^(2/n)K₀/|N_K b|^(2/n). With a quasipolynomial cofactor budget and logarithmic K₀ this test cannot cover linear normalized homogeneous minima.
