# Recovering suffix counts from signed Euler exponents of a carry section

Suppose the measured root histogram is given by K constant-count progressions at a common step. Fix a cut, divide the suffix weights by their common divisor q, and let H(Z)=∏(1+Z^w) over the resulting positive suffix weights. For each representative of an occupied residue profile, the measured runs give a sparse integer polynomial N=(1−Z^v)HL after removing the least exponent. Here v is the known section step, L is the similarly shifted prefix carry polynomial, and c=L(0)=N(0)>0. There are O(K) representatives and each N has O(K) terms. [Acquiring all residue shapes](BLIND_CARRY_SECTION_PREPARATION.md)

Assume some representative admits the ordinary rational-function identity

    L(Z) = c ∏_(d≥1) (1−Z^d)^{ν_d},

with at most h nonzero signed integer exponents. The algorithm acquires the directions d and multiplicities ν_d. They may encode very long integer progressions and repeated binomial factors. Since L(1)>0, Σν_d=0. The useful sparsity parameter h counts distinct directions after cancellation. This is a sufficient property of the chosen section. Coprimality of different sections alone does not imply this property.

## Acquisition from even moments

Form the series through order 4h of log(C(e^t)/C(1))−log(H(e^t)/H(1)), where C=N/(1−Z^v). All nonconstant coefficients are rational. To compute C(e^t), divide N(e^t)/t by (1−e^(vt))/t. Both numerators vanish before division by t, and the new denominator has constant −v. Power sums of the O(K) known endpoint exponents give N(e^t) through order 4h+1. The written suffix bit weights give the moments of H by multiplying truncated series. Using a different monomial shift for the section only changes the linear log coefficient.

Write B_j for the Bernoulli numbers with B₂=1/6. For 1≤j≤2h, multiply the coefficient at t^(2j) of the log difference by (2j)(2j)!/B_(2j). The result under the stated hypothesis is

    S_j = Σ_d ν_d (d²)^j.

Indeed the even coefficients of log((exp(x)−1)/x) are B_(2j)/((2j)(2j)!), as follows by differentiating this formal series. The logarithmic singularity cancels because Σν_d=0. Subtracting the suffix contribution at these scaled moments can also be done directly as (2^(2j)−1)Σ_w w^(2j).

The h-by-h Hankel matrix with entries S_(i+j+1), indexed from zero, factors as V diag(ν_d d²) Vᵀ with Vandermonde columns. If the promise holds, its rank is the number of distinct directions and its leading square block of that size is nonsingular. Solve the monic recurrence, factor its univariate locator, require the roots to be distinct positive perfect squares d², and recover the ν_d by a Vandermonde solve. Test integrality, the zero sum, and all available moments. Rank zero proposes the constant model. Exact rational arithmetic has polynomial bit cost in h, the written endpoint sizes and the count bit lengths. When the Hankel rank pattern or root conditions fail, reject the proposal.

## Size bounds and verification

Let s be the number of terms of N and m the number of written bits. On a genuine Euler model, N is a nonzero constant times a product of integral powers of 1−Z^j. For E_j its signed exponents, put A_n=Σ_(j|n)j E_j/n. The cosine coefficients of log|N(exp(2πit))| are −A_n, from the L² expansion of log|1−exp(2πit)|. The Turán–Nazarov sublevel bound on the s-term polynomial gives variance O(s²) for its log modulus by integrating the exponential tail of log(sup|N|/|N|). Thus Σ A_n²=O(s²). Möbius inversion gives E_j=Σ_(k|j) μ(k) A_(j/k)/k, so |E_j|≤(Σ1/k²)^(1/2)(Σ A_n²)^(1/2)=O(s). Subtracting the known suffix exponents and the one step v proves max|ν_d|=O(K+m). [Sparse log-modulus estimate and inversion](DOUBLING_CHAIN_WINDOW_BOUND.md)

At the largest occupied d in a nonconstant L, the valuation at a primitive dth root equals ν_d. Since L is a polynomial, ν_d is positive. Hence φ(d)≤deg L, and φ(d)≥sqrt(d/2) gives d≤2(deg L)². The degree of L is known from deg N−v−deg H. These bounds give input budgets before accepting any proposal. One may explicitly impose a multiplicity budget R and report failure if exceeded. Taking R of order (K+m+2) with a sufficiently large absolute constant covers the stated Euler class.

Verify the proposed normalized identity by clearing negative powers:

    N ∏_(ν_d<0)(1−Z^d)^(−ν_d)
      = c(1−Z^v) H ∏_(ν_d>0)(1−Z^d)^ν_d.

The coefficient one-norm of the difference is bounded by

    U = ||N||₁ 2^(Σν_d⁻) + c 2^(1+m_suffix+Σν_d⁺),

where ν⁺ and ν⁻ are positive and negative parts. A degree bound D is the maximum of the degrees of the two displayed sides, computed by addition. Draw a prime larger than max(U,D/ε) and evaluate at a uniform field point. A false identity remains a nonzero polynomial modulo that prime, so its chance of passing is at most ε. True proposals pass at every point. A prime in a dyadic interval above this cutoff can be found in expected polynomial bit cost by random sampling and primality testing. Its required bit length is O(log(1+||N||₁)+m+hR+log(2+D)+log(1/ε)). Evaluation uses sparse powers and the original list of suffix bits. Allocate error across all attempted sections and cuts. No test requires a numerical scan through D. The transcript counts below are exact when the verified identity holds.

## Pricing one suffix target

Write N=Σ_e n_e Z^e. Expand each finite numerator factor with ν_d<0 by selecting j_d between 0 and −ν_d and weighting it by (−1)^j_d binom(−ν_d,j_d). For that selection and a sparse term e, subtract e+Σ d j_d from the target to get t. The remaining coefficient equals the weighted number of nonnegative integer solutions of

    v b₀ + Σ_(ν_d>0) d b_d = t,
    weight = ∏_(ν_d>0) binom(b_d+ν_d−1,ν_d−1).

A negative t contributes zero. Sum with the finite factors and n_e, then divide by c. This is the desired physical suffix count, including all its binary multiplicities.

There are at most s(R+1)^h finite selections and at most h+1 variables in each bounded count. The polynomial weight can be expanded with at most (R+1)^h monomials of total degree at most hR. Coefficient bit lengths are polynomial in hR and log(2+t). Weighted bounded lattice counting uses the short rational generating function of the equality slice of the box 0≤b_i≤t. Apply Euler derivatives for each polynomial weight and take the value at one. To see the cost in the orders, per simplicial cone retain the truncated multivariate Taylor coefficients through the requested derivative orders. Perturb at one along a generic integer vector nonorthogonal to its cone rays. Through derivative order hR, the pole order along this perturbation is at most h+1+hR. Truncated multiplication and rational expansion therefore use (2+hR)^{O(h+1)} operations per cone and polynomial bit sizes in the written ray data, hR and log(2+t). This bound is polynomial in R at fixed h and permits quasipolynomial R. The bounded-dimensional cone decomposition uses (written size)^{poly(h+1)} operations with the dimension overhead described in the chain-window argument. For h polylogarithmic and K quasipolynomial all these costs, including the measured-section search, remain quasipolynomial. [Weighted lattice sums](https://arxiv.org/abs/math/0410111) · [Dimension accounting](DOUBLING_CHAIN_WINDOW_BOUND.md)

At a cut that passes, the same section prices every remaining subtotal. If a written order or paid order menu supplies passing cuts at all the required suffix positions, exact prefix completion counts give the conditional rank, inverse rank and uniform state. The moment test by itself gives no coverage guarantee for another cut.

## A dyadic example with exponentially long Bézout certificates

Choose odd G>b and odd l=2^j+1. Put u=G(l+1) and v₀=Gl. The two positive prefix weights u−v₀ and u+v₀ are odd. At the cut q=2, after independently shifting the two sections to start at zero, their carry polynomials are

    L₀=1+Z^u,       L₁=1+Z^v₀.

All suffix weights are even before division by q. For example, choose H to be one long binary interval. The physical root then consists of four translates of a step-two interval, with at most eight jumps. Fixed extra suffix binomials keep the jump count bounded.

Suppose Laurent polynomials A,B over the rationals produce a nonzero carry combination A L₀ + B L₁ of diameter ≤b. Reduce modulo 1+Z^v₀. In this quotient (1+Z^u) has inverse (1/2)Σ_(j=0)^(l−1)(−Z^u)^j because l is odd and Z^(ul)=1. Its l terms occupy different exponent residues modulo v₀, all multiples of G. The exponents of the short nonzero result are pairwise distinct modulo G. Its product with the inverse therefore retains at least l distinct terms after reduction. Each Laurent term of A reduces to just one signed term. Thus A, and hence the whole translated dictionary combination, needs at least l shifts. The argument applies to every short quotient and allows arbitrary offsets. At the same cut each measured carry needs just two signed Euler directions.

In the replay G=268,435,457, l=1,099,511,627,777, and H is an interval of length 2^95 times (1+Z^7)³(1+Z^17). The 62 measured runs yield two sections. The moment algorithm recovers their directions and multiplicities without either prefix weight as a calibration input. Independent interval counts agree on 44 targets per section, including points beyond the suffix degree. A separate general cut recovers multiplicities −8 and +8 and passes another 44 counts. Fixed modular evaluation points in this reproducible run serve as arithmetic checks. The probabilistic bound uses fresh uniform points. [Executable carry calibration](../code/experiments/carry_euler_calibration.py)
