# Exact rounded-path aggregates and the remaining selection problem

Alexander Kolpakov

The rounded-path aggregate has a valid polynomial bit price. Bijective mixed-radix boxes admit a simpler product-moment implementation. Neither calculation alone certifies a shortest vector. The aggregate, its readout guarantee and the limitations below were independently checked. No numerical experiments or quantum executions were performed.

## Three variables for energy, five for linear amplitudes

Fix rounding as floor after adding one half. After clearing denominators, each coordinate is x_i(t)=floor((a_i t+c_i)/d_i), where d_i>0 and L<=t<=U are binary integers. For a row-pair term introduce integer z_i,z_j with

    d_i z_i <= a_i t+c_i <= d_i z_i+d_i-1,
    d_j z_j <= a_j t+c_j <= d_j z_j+d_j-1.

This is a bounded rational polytope in three integer variables. Sum G_ij z_i z_j p(t) on its integer points and add over i,j. Signed slopes, offsets and Gram entries are harmless for exact summation. The fixed-dimensional weighted generating-function theorem gives polynomial bit complexity in the written data and the numerical degree of p. Output bits are polynomial: coordinate heights and log(U-L+1) are charged.

This is established machinery, already used by [weighted radix carries](../../WEIGHTED_RADIX_CARRIES.md#fixed-copy-counting-with-unrestricted-strides). See [De Loera, Hemmecke, Köppe and Weismantel, Lemma 3.1](https://arxiv.org/pdf/math/0410111#page=3).

For a physical linear amplitude, q(x)p(x)^2 is quartic. Expand first: each monomial uses at most four floor values and t, hence dimension at most five. If a coordinate is a difference of two floors, select one floor from each factor during expansion; at most sixteen terms arise per quartic monomial, without doubling the dimension.

More generally, p(t,x)=p_0(t)+sum_i p_i(t)x_i, with deg p_i<=k, still uses at most four floor values per numerator term and unary degree at most 2k. Its moment matrices have order at most (D+1)(k+1). Remove zero-norm feature combinations by exact linear algebra. Rational threshold optimization has polynomial cost in D,k and the written bits. This prices a variational operation, not exact-SVP coverage.

For arbitrary physical degree k the number of floor reads per term grows. Fixed-dimensional complexity must not then be cited with an unspecified uniform bound. Taking high powers of the dense objective has the same issue: expanding q^k introduces many joint-coordinate terms.

## Radix prefixes reduce to product boxes

Let 0<=d_i<m_i, x_i=d_i-R_i, L_i=product_{j<i}m_j, and

    t=sum_i L_i d_i,    M=product_i m_i.

The box and addresses 0,...,M-1 are in bijection. The inverse label t is affine in physical coordinates. A prefix t<T is a disjoint union of at most D Cartesian digit boxes: fix higher digits, decrease the first unequal digit, and leave lower digits unrestricted. An interval sum is the difference of two prefix sums. Empty and full prefixes are immediate. This decomposition already appears in the [radix note](../../WEIGHTED_RADIX_CARRIES.md#a-one-dimensional-order-for-all-source-intervals).

For a physical monomial with exponents e_i, form truncated exponential generating functions

    F_i(z)=sum_{a=0}^K (L_i^a z^a/a!) sum_{d_i in its interval} d_i^(a+e_i).

Then j! times coefficient z^j in product_i F_i is exactly sum_box t^j product_i d_i^e_i. Binary-interval power sums and truncated multiplication have polynomial bit cost in D,K, fixed physical degree and the input bits. Shifted physical coordinates are handled by shifted powers. For the trial space above, physical degree is at most four. No address scan is needed.

For scalar address weights, let F_i^(a)(z)=sum x_i^a exp(L_i d_i z), truncated through degree 2k, for a=0,1,2. Set F=product F_i^(0), U_i=F_i^(1)/F_i^(0), V_i=F_i^(2)/F_i^(0). The energy-weighted series is

    F (sum_i G_ii V_i + 2 sum_{i<j} G_ij U_i U_j).

Nonempty boxes give positive constant terms for the divisions. Ordinary series arithmetic costs O(D²(k+1)²) per box and O(D³(k+1)²) per interval, with polynomial intermediate bit lengths. Powers cost O(k log M) bits and factorials O(k log k); degree is charged numerically.

On the full box, unary address degree k is physical degree k, and the larger trial space p(t,x) has physical degree at most k+1. It is contained in the existing [physical Ritz ansatz](PHYSICAL_POLYNOMIAL_RITZ_SEARCH.md), though this restricted space can be evaluated more cheaply. Different intervals and different readout rules require their own analysis.

## What exact bisection supplies

Use nonnegative weights, such as p squared. Signed summation alone does not define a conditional mean. Delete zero-image addresses before optimization or readout. For a single rounded line they form one integer interval, obtained by intersecting its rounding slabs. For bijective radix encoding there is at most one zero address. These exclusions have bounded exact cost. Report empty support or zero mass explicitly.

Let V be total weight and N total weighted energy. A positive-mass half has ratio at most N/V. Exact interval sums permit O(log M) bisections and an explicit nonzero word of energy at most the initial mean. Equivalently, retain positive mass and a nonpositive signed sum of (q-U)p squared; strict negativity gives energy below U, equality gives at most U. All comparisons can be exact.

After clearing Gram denominators so that all energies are integral, an exact minimum follows if the mean is below L+1 for a separately certified integral lower bound L. Neither summation nor bisection supplies that mean gap on arbitrary Grams. The [earlier rounded-moment review](../global-unconditional-audit-2026-12-06/THETA_AGGREGATES_ROOT_REVIEW.md) already distinguishes exact moments from minimum-bearing coset acquisition.

## A bound on address-polynomial concentration

Let p be a nonzero real polynomial of degree at most k>=1 on addresses 0,...,M-1, and A its maximum absolute value on the real interval. Markov's inequality gives max|p'|<=2k² A/(M-1). From a maximizer, a one-sided interval of length (M-1)/(4k²) fits inside the domain and has |p|>=A/2. When M-1>=8k² it contains at least (M-1)/(8k²) integer addresses. Hence

    max_t |p(t)|² / sum_u |p(u)|² <= 32k²/(M-1).

If M-1>=64k², deleting one address preserves positive mass and increases this bound by at most two. Degree zero has the exact uniform bound instead.

For the full ternary cube and G=I_D, M=3^D. Delete its zero word. Exactly 2D² remaining words have energy at most two. Their mass is at most epsilon_D=128k²D²/(3^D-1). Other words have energy at least three, so every such weighted mean is at least 3-2 epsilon_D. For polynomially bounded k this exceeds two at large D, although the minimum is one. Coefficients of arbitrary height are allowed.

This bounds the initial mean certificate for scalar address weights. It does not bound the actual word returned by bisection, physical-coordinate amplitudes, adaptively acquired short intervals, or arbitrary algorithms.

## The specified readout can itself fail

Take G=[[4,3],[3,4]], with cheapest-column incumbent four. The inverse diagonal is 4/7, so the incumbent-derived radius is floor(4/sqrt(7))=1. Its actual search box is ternary. Label t=3(x+1)+(y+1), deleting zero label 4. Energies at addresses 0,...,8 are

    14, 4, 2, 4, [zero deleted], 4, 2, 4, 14.

For affine index amplitudes the moment matrices are diagonal in {1,t-4}. Their Rayleigh quotients are 6 and 136/15. Thus the optimal affine amplitude is constant, uniquely up to scaling.

Specify inclusive-midpoint bisection with a left preference on ties. Halves [0,4] and [5,8] both have mean six. It selects [0,4]. Its subinterval [0,2] has mean 20/3; [3,4] has just the eligible label 3, mean four. The output is (0,-1), energy four. Gcd normalization and comparison with the incumbent do not improve it.

The true minimum is two, precisely at plus or minus (1,-1): the form equals 7(x+y)²/2+(x-y)²/2, and x+y and x-y have the same parity. This is an independently checked arithmetic failure of that scalar affine-index rule. It makes no claim about joint physical-coordinate amplitudes, higher degree, other tie choices or adaptive rebasing.

## Remaining task

The aggregate is fully priced; an exponential number of addresses does not make its computation exponential. The missing result is a uniform rule acquiring a useful weight or interval and retaining a minimum through readout at the required total cost. Previous mean obstructions do not exclude every new readout, while exact moments alone do not prove success. The unrestricted exact-SVP target remains open.
