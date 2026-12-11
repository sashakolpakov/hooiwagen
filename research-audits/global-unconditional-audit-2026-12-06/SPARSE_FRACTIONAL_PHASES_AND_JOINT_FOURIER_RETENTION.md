# Sparse fractional phases and joint Fourier retention

Alexander Kolpakov — Advent 2026

Analytical proof note, 11 December 2026.

The external research peer proposed sparse half-integral phases. This note derives the summed rotation bound and improved joint determinant scale, and proves the resulting actual-law statement. Sparsity improves a retention estimate. It does not import the nonzero-tag contrast of the earlier dense binary phase bank, and it supplies no useful original-cut probability.

## 1. Actual quotient, phase gauges and support

Let K be the degree-n dyadic cyclotomic field, R its ring of integers and r a fixed native source rank. Let V contain R^r be an actual written R-module lattice in K^r. Put

    H=V/R^r,       q=|H|,       Q=q^(1/(rn)).

Use the normalized coefficient metric q0 on K^r. Center every ordinary power-basis coefficient in one fixed half-open interval of length one. Suppose a fixed protected original word x in V satisfies

    0<q0(x)<=U<1/4.

Then x and all its signed rotations are already centered. The exact original metric and source transport are retained separately.

For a written rational phase row gamma in K^r, prepare the uniform state on H with phase

    f_gamma(h)=exp(-2 pi i <gamma,z(h)>),

where z(h) is its actual centered representative. Apply the positive-sign QFT on the finite abelian group H. The measured character is represented by d in R^r/V*, and the actual scalar tag is

    a=bar(d-gamma),        y=[a dot x]_R.

The scalar belongs to K, and has n ordinary coefficients. Changing d by V* changes its uncentered value by R: dual integrality applied to every root rotation proves field-valued integrality, not merely an integral trace.

If h0 is any integral coefficient row in R^r, multiplication of the input phase by exp(-2 pi i <h0,z>) is a character of H. Thus replacing gamma by gamma+h0 relabels the output d by d+h0 and leaves a and the law of the actual tag unchanged. This identity permits a fixed written integral gauge. Remove the integer parts of the phase coefficients, and let S be the positions whose remaining coefficient is nonzero. Write s_l for the support size on track l and s=sum_l s_l. Half-integral phases are a special case. The coefficient magnitudes need not be equal.

When s=0 the phase is an integral character, so its QFT output makes a dot V integral and y is identically zero. This case is not inserted into the positive balanced weights below. Assume s>=1 for the displayed nonzero-parameter bounds.

## 2. Only supported coordinates contribute to a carry

For i=0,...,n-1 set x_i=zeta^i x and

    epsilon_i=sum_{(l,j) in S} |(x_i)_(l,j)|.

For each coordinate, the projection of the finite group H is a finite cyclic grid. The corresponding coordinate of x_i belongs to that grid. Translation by this centered coordinate wraps exactly its absolute fraction of the grid, including even grid orders and the fixed half-open endpoint convention.

Outside the supported-coordinate wrap set, f_gamma(h+x_i)/f_gamma(h) is the constant exp(-2 pi i <gamma,x_i>). Wraps in unsupported coordinates contribute an integral phase and do not alter that equality. The union bound is therefore epsilon_i, rather than the full coefficient l1 norm of x.

The usual translation identity and telescoping j successive translations give the exact characteristic estimate

    |1-E exp(2 pi i j <x_i,d-gamma>)| <= 2 j epsilon_i.

This is pointwise in every supplied phase. It uses the actual zero-offset phase law on H; no independent-offset or physical-dual mixture has been substituted.

For a centered real reading Z_i=<x_i,d-gamma> mod Z and 0<t<=1/2, average the first ceil(1/t) characters. On |Z_i|>=t their mean has absolute value at most 1/2. The preceding characteristic bound yields

    Pr(|Z_i|>=t) <= min(1,4 epsilon_i/t).

Up to the fixed reversed power-basis order and signs, these are precisely the n coefficients of y. The signs do not affect the absolute-value estimates.

Every signed cyclic rotation visits every coefficient position on each track once. Consequently

    sum_i epsilon_i
       =sum_l s_l ||x_l||_1
       <=sqrt(n) sum_l s_l ||x_l||_2
       <=sqrt(n U) (sum_l s_l^2)^(1/2)
       <=s sqrt(n U).

This is the improvement: the rotation sum charges the actual fractional support, not all rn phase coordinates for each reading.

## 3. Several actual outputs and a total norm quantile

Take m Fourier outputs with written phases whose fractional supports each have size at most s. They may share one phase; the phases may also be chosen adaptively, provided the finite sampler contract holds conditioned on the preceding history. The following argument needs no independence of the resulting scalar tags.

For any B>0, truncated-square integration gives

    E min(|Z_(j,i)|^2,B) <= 8 epsilon_(j,i) sqrt(B).

Since an untruncated sum exceeding B forces the sum of its individually B-truncated terms to be at least B,

    Pr(sum_j q0(y_j)>B)
       <=(8/sqrt(B)) sum_(j,i) epsilon_(j,i)
       <=8 m s sqrt(n U)/sqrt(B).

Thus for 0<beta<1 the rational choice

    B=64 m^2 s^2 n U / beta^2                                      (1)

retains the actual joint tag of the fixed protected word with probability at least 1-beta. A total finite-sampler error eta changes this lower bound by at most eta; any separately recognized canonical failure is charged as well. A bounded adaptive portfolio requires its usual total confidence allocation.

For differences of two independent outputs conditional on a common phase, the characteristic error doubles. Replacing 64 by 256 is a safe version of (1). That variant must retain the same common-phase law; this note does not claim that different physical-offset models have the same probabilities.

No nonzero-tag event follows from (1). In particular sparse phases cannot inherit the earlier dense binary bank's simultaneous carry contrast merely because both constructions use half-integral coefficients.

## 4. The exact general-rank determinant gate

Form the actual written shear lattice

    Gamma_a={(u,v_1,...,v_m):u in V, v_j-a_j dot u in R},

with metric q0(u)+rho sum_j q0(v_j). Its covolume before metric weighting is q^(-1), and its squared normalized determinant is

    g(Gamma_a)=(rho^m Q^(-2r))^(1/(r+m)).

On (1) its actual protected tag has cost at most U+rho B. Choose

    rho=m U/(r B),       E=(r+m)U/r,
    A_(r,m)=(r+m)^(r+m)/(r^r m^m).

The exact sufficient strict gate is

    A_(r,m) U^r B^m < Q^(-2r).                                (2)

The full canonical prefix through squared slope E is then proper and has native rank at most r+m-1. It retains the actual protected tag outside the charged omissions. It need not have rank at most r, and its original projection need not be a proper submodule. All integer corrections are present in Gamma_a.

The gate is rationally decidable: raising (2) to the n-th power replaces Q^(-2rn) by q^(-2). If U<=c n/Q^2 for known c>0, substituting (1) gives the sufficient scale

    Q > (8 m s/beta) A_(r,m)^(1/(2m))
          c^((r+m)/(2m)) n^(1+r/(2m)).                         (3)

Only positive parameters U,B,beta are used in the displayed weights.

## 5. Frame composition and complete costs

The preceding theorem applies to any acquired exact frame with the stated cap; it has no short-basis, quotient-cyclicity or nonunit-label hypothesis. Finite-group SNF, actual label lifts and the rational graph arithmetic are polynomial in their written heights. The phase supports and integral gauges are computed directly from the written phase rows.

The canonical-adapted frame contract is Q comparable to the chosen enlargement D and U<=c n/Q^2, preserving all original ties and their exact objective. The [direct shifted-Gaussian construction](SHIFTED_GAUSSIANS_AND_LOW_SCALE_CANONICAL_FRAMES.md) proves its base scale D=O_r(n sqrt(log(2n))/epsilon). The uniform shifted-Poisson ratio gives Gaussian tails for each local coordinate, the union over O_r(n) such coordinates gives local error O_r(n sqrt(log n))s_j, and the product of canonical scales cancels from the index. Its bounded verified repetitions acquire such a frame with any supplied total confidence and logarithmic confidence cost. This separately proved contract closes the all-input numerical composition below; the sparse-phase actual-law lemma itself does not depend on the improved base scale.

For fixed positive epsilon,beta and fixed r,s, choose a fixed integer m. A sufficiently large enlargement satisfying both the frame bound and (3) is O_(r,s,m)(n^(1+r/(2m))). Equivalently, for any fixed delta>0 and m>=r/(2delta), a scale O(n^(1+delta)) suffices. This comparison is made by exact integer-power inequalities; no irrational exponent oracle is used.

For m=ceil(log(2n)), (3) is O_(r,s,beta)(n log(2n)), which also dominates the direct shifted-Gaussian base scale. Its canonical call has growing native rank r+m and costs at most

    2^O(log^8(2n)) poly(written source and accuracy heights).

For fixed r,m the cost remains strict 2^O_(r,m)(log^2(2n)) times a fixed polynomial in the original height. Supplied phase lengths, beta, sampler accuracy and total failure-confidence lengths are charged. Polynomial-height phases, such as one chosen half-integral coordinate, give a completely source-computable specialization. A phase portfolio multiplies the cost by its actual size; no exponential support choice is hidden.

The conclusion is a quantitatively stronger retained joint tag section. It is not a nonzero or proper-original-cut guarantee. A single-tap phase has a one-dimensional cyclic spectral structure, which can be neutral; this theorem makes no contrary assertion.

Dependencies: the actual arbitrary-phase translation law and fixed-rank scalar graph are developed in [Chapter 40](../../manuscript/advent-2026-working/CALIBRATED_FOURIER_SECTIONS_AND_ORIGINAL_RETENTION.md), [Chapter 41](../../manuscript/advent-2026-working/DETERMINISTIC_FRAMES_AND_SCALAR_FOURIER_EQUATIONS.md), and the [fixed-rank analytical proof](DETERMINISTIC_FIXED_RANK_FRAMES_AND_SCALAR_FOURIER_EQUATIONS.md). The direct joint truncation and graph optimization are proved in the [stacked-output companion](STACKED_SCALAR_FOURIER_OUTPUTS_AND_SHARED_WORD_NEUTRALITY.md). The separate [shifted-Gaussian frame theorem](SHIFTED_GAUSSIANS_AND_LOW_SCALE_CANONICAL_FRAMES.md) is stated above.
