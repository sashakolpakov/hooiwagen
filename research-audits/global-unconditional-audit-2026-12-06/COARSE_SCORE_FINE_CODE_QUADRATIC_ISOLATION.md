# A coarse random score and fine exact code in one affine quadratic

Analytical proof audit, 2026-12-09. All four full private and final source-copy reviews by root, proof auditor, Socratic peer and results auditor: PASS. Mathematics and citations are frozen; the final update records review status only.

This combines a supplied bounded integer reading chart, elementary randomized isolation, and exact quadratic-value decoding. The gap guarantee concerns the first nonzero WORD values of the perturbed quadratic. It is not a strict continuous polynomial-certificate margin, and no uniformly passing relation is supplied.

## 1. Written chart and parameters

Let L be an original lattice of ordinary rank h, with positive rational quadratic q and exact grade step Delta>0, so q(L) is contained in Delta Z. Let C0>0 be a declared original cap. Supply an integer reading map y:L->Z^N of full rational column rank, with its exact original-coordinate matrix and inverse on its image. Assume the real ellipsoid q<=C0 satisfies |y_i|<=R for a written integer R>=1. The image need not be all Z^N; original image and membership tests are retained. All chart acquisition and original heights are charged separately.

Let A=4R+1, Lcode(y)=sum_(i=0)^(N-1) A^i y_i, and

    Lmax=R(A^N-1)/(A-1),  M=16(Lmax+1).

Then |Lcode|/M<1/16 throughout the real coordinate box. The numerical M can be exponential in N log R, but its bit length is O(N log(2R)). The code is injective on integer points of [-R,R]^N by balanced-base uniqueness.

Choose independent uniform integer weights w_i in {1,...,4NR}. Put

    S(y)=sum_i w_i y_i,  Smax=R sum_i w_i,
    c=Smax+2,  U=2Smax+3,
    a(y)=c+S(y)+Lcode(y)/M,
    epsilon=Delta/(8U^2),  Q=q+epsilon a(y)^2.          (1)

On the entire original real cap, 1<a<U. Thus 0<Q-q<Delta/8 there, while Q>=q globally. Q is an affine positive quadratic: its quadratic part is positive definite, and its constant and linear terms are retained. Its written height is polynomial in N,log R and the original chart/metric/cap heights. There is no enumeration of the box or of M possibilities. Since Smax<=4N^2R^2, U<=8N^2R^2+3; unlike the fine denominator M, the numerical inverse of epsilon/Delta is polynomial in N,R.

## 2. Isolation probability and a priced first gap

Let S0 be any fixed nonempty subset of the integer box. For one coordinate i, freeze all other weights and, for each possible value b in [-R,R], minimize the remaining score among points of S0 with y_i=b. The resulting lower envelope consists of at most 2R+1 affine lines with distinct integer slopes b. It has at most 2R breakpoints. Thus at most 2R integer choices of w_i can make two different coordinate values jointly optimal. If the full minimum score is not unique, two minimizers differ in some coordinate and the corresponding breakpoint event occurs. The union bound gives

    Pr[S has a unique minimum on S0]>=1-N(2R)/(4NR)=1/2. (2)

This proof does not enumerate S0 or assume a bound on its size. The drawing cost is polynomial in N and log R. It does not provide a flag identifying successful draws.

Apply (2) to the unknown set of all nonzero original q-minima, assuming C0 contains that set. On a successful draw every other q-minimum has score at least one higher. The fine code changes a difference by less than 1/8, so its a-value is at least 7/8 higher. Both a-values exceed one. Therefore the squared a-value, and hence Q, has a gap greater than epsilon between the winner and every other q-minimum. A word of any larger original q-grade has q at least mu+Delta, while the winning Q-value is below mu+Delta/8. Consequently the first nonzero Q-value is attained at one original q-minimum and has global next-word gap at least

    min(epsilon,7Delta/8)=epsilon.                    (3)

Here the comparison is over original nonzero words; the original zero word is excluded separately. Outside the declared cap, higher q-grades cannot beat that winner because Q>=q. Even on an unsuccessful draw, the fine code resolves all ties inside a coarse score class, and different integer scores remain ordered. Thus Q still isolates a unique original q-minimum, but its gap need not satisfy (3).

The bound is absolute in the units of q. Since the winning value is at most C0+Delta/8 and C0>=Delta in this nonempty setting, the relative gap on a good draw is at least Delta/(9U^2 C0). The numerical ratio C0/Delta is therefore explicit. No inverse-polynomial relative gap is asserted when that ratio is exponentially large in the input height.

## 3. Exact recovery from any supplied Q-value

For a rational proposed value b>=0, form q_b=Delta floor(b/Delta) and t=(b-q_b)/epsilon. Test whether t is a nonnegative rational square, by exact integer square-root tests on its reduced numerator and denominator. In this affine construction a>1 on the cap, so the relevant root is the positive rational s=sqrt(t). Require M(s-c) to be an integer. Its centered remainder modulo M must be Lcode, since |Lcode|<M/16. Decode this integer in balanced base A for exactly N digits, requiring every digit in [-R,R] and a zero remaining quotient.

Use the full-rank reading map to reconstruct the unique original rational coordinate vector. Check its actual lattice/image membership, nonzero condition when required, q<=C0, q=q_b, and Q=b exactly. These tests handle every false proposal, and at most one original word is returned. The same procedure works for every random seed, not only a successful isolation draw. Rational content roots are acquired by the rational-coordinate polynomial gcd method of [ISOLATED_QUADRATIC_VALUE_READOUT](ISOLATED_QUADRATIC_VALUE_READOUT.md) and then processed individually.

The bit cost is polynomial in N, log R, original chart/data heights, and the proposed value's height. It has no numerical dependence on M. Fine-code denominators remain present in the whole-source coefficient arithmetic; polynomial word-value separation does not assert that they are harmless for a polynomial certificate search.

## 4. Acquiring the hypotheses on canonical unitary inputs

The bounded chart is not assumed free on arbitrary input. The existing paired primal/dual frame construction in [the full-chart construction](../dyadic-single-row/JOINT_COORDINATE_GRAPH_CUT.md#acquiring-a-full-chart), supplies it for fixed ring rank. Here is its exact composition for an original canonical unitary ideal of ordinary dimension n, with q=Tr(x bar(x))/n and determinant one.

Put Phi_n=(sqrt(n)+7)^2/(2pi). The inherited frame procedure returns a nonzero primal incumbent of squared energy C and n independent ordinary dual words y_i of maximum length b, with

    sqrt(C)<=Phi_n lambda_1(L),
    b<=Phi_n lambda_n(L^#),
    sqrt(C)b<=n Phi_n^2.                              (4)

The last line is transference. Saturate successive rational spans of the y_i in the full dual, lift primitive quotient generators, and size-reduce in that order. The resulting full ordinary dual basis v_i has norm at most sqrt(1+(n-1)/4)b. Its readings give an exact intrinsic Z^n chart, with inverse map acquired by integer normal forms. Through C0=2C one may therefore choose

    N=n,
    R>=sqrt(2)*sqrt(1+(n-1)/4)*n*Phi_n^2,
    for example the integer R=8192 n^4.               (5)

The explicit choice uses Phi_n<=64n and sqrt(1+(n-1)/4)<=sqrt(n), so it involves no comparison arbitrarily close to a transcendental boundary. Tighter actual bounds can be computed directly from rational inverse Gram diagonals. All frame calls, flag saturations, bit heights, and failures retain the inherited expected quantum n^O(log n) poly(original beta) contract. A verified supplied chart/incumbent with these bounds is an alternative input; no hidden short chart is guessed.

Canonical unitary integrality gives Delta>=1, and Minkowski's coefficient normalization gives mu<=n. Thus C<=Phi_n^2 n and C0/Delta<=2Phi_n^2 n=n^O(1). The parameters in (1) have polynomial numerical inverse epsilon, and (3) has an inverse-polynomial relative gap on a successful draw, independently of the ORIGINAL written ideal height. The fine code has only O(n log n) bits in this acquired chart. This proves a uniformly acquired distribution of exactly decodable affine quadratics with the claimed gap probability on these inputs, not a minimum-bearing equation.

The use of a doubled incumbent also makes the cap contract safe: the incumbent has Q-value below C0, since C>=Delta. A Q-sublevel no larger than that value lies inside q<=C0 because Q>=q. Consequently original-cap readout followed by the exact Q-filter covers such a sublevel. No empty-sublevel conclusion follows without an independently complete supplied-equation cover.

## 5. Prior credit and limits

[TERNARY_MINIMUM_ISOLATION](../../TERNARY_MINIMUM_ISOLATION.md) already supplies blind additive-score isolation and separates it from capped occupancy/readout. The elementary lower-envelope proof above applies directly to bounded integer coordinates. [JOINT_COORDINATE_GRAPH_CUT](../dyadic-single-row/JOINT_COORDINATE_GRAPH_CUT.md) and [QUARTIC_UNIT_READING](../dyadic-single-row/QUARTIC_UNIT_READING.md) supply the uniformly acquired bounded-width intrinsic chart. [ISOLATED_QUADRATIC_VALUE_READOUT](ISOLATED_QUADRATIC_VALUE_READOUT.md) supplies the exact grade/code decoder; the present coarse score and fine rational code separate its decoding precision from its first-value gap. All these dependencies are existing source results; no mathematical executable is invoked here.

The affine Q still fits the ONE-quadratic whole-source arithmetic interface. However, the complete coefficient module can retain the fine denominator M. A polynomial gap between its first WORD values does not imply a useful strict continuous norm margin or an integer-valued polynomial of affordable degree. The homogeneous-Q-ball formula in the [cycle proof](ISOLATED_QUADRATIC_QUARTIC_NORM_CYCLE_MOMENTS.md) does not automatically cover this affine Q. The [affine-ball companion](AFFINE_ISOLATED_QUADRATIC_NORM_CYCLE_MOMENTS.md) supplies the required center translation and centered-degree accounting. The cycle proof's original-q-ball affine-feature mode has a separate, already explicit contract.

No growing-minimum family with a uniformly passing F(Q,W), successful coefficient-support portfolio, capped occupancy algorithm, or unconditional exact SVP algorithm is proved. The positive result is the acquired bounded-gap and exact-decoding isolation distribution with all stated numerical and bit costs.

All four full private and final source-copy analytical reviews: PASS. Mathematics and citations are frozen. No implementation, benchmark or unconditional global SVP algorithm is asserted.
