# Dyadic parameters for coarse-score and fine-code quadratic isolation

Research audit, 2026-12-09. Root proposed rounding both encoding denominators to powers of two; proof auditor checked the exact source arithmetic, decoding and gap constants. All four full private and final repository-copy reviews by author/proof auditor, root, Socratic peer and results auditor PASS. Mathematical body and citations are frozen after all four final reviews. No mathematical execution is used.

## 1. Original input and rounded parameters

Use the written-chart interface of [COARSE_SCORE_FINE_CODE_QUADRATIC_ISOLATION](COARSE_SCORE_FINE_CODE_QUADRATIC_ISOLATION.md). An original lattice Lambda has positive rational quadratic q, a rational grade Delta>0 with q(Lambda) contained in Delta Z, and a declared original cap C0>0. The supplied integer reading map y:Lambda->Z^N has full rational column rank, with its exact inverse on its image. The real ellipsoid q<=C0 satisfies |y_i|<=R for a written integer R>=1. Original membership and reading-image tests remain part of every readout. The chart's acquisition and heights are charged separately.

Put A=4R+1, L(y)=sum_(i=0)^(N-1) A^i y_i, and Lmax=R(A^N-1)/(A-1). Draw independent uniform integer w_i in {1,...,4NR}, and put S(y)=sum_i w_i y_i, Smax=R sum_i w_i, c=Smax+2, and U=2Smax+3. Define

    M=least power of two at least16(Lmax+1),
    E=least power of two at least8U^2,
    a(y)=c+S(y)+L(y)/M,  epsilon=Delta/E,
    Q=q+epsilon a(y)^2.                                  (1)

Then 16(Lmax+1)<=M<32(Lmax+1) and 8U^2<=E<16U^2. Throughout the real coordinate box, |L|/M<1/16 and 1<a<U. Consequently Q is a positive affine quadratic, Q>=q everywhere, and on the declared original real cap

    0<Q-q<Delta/8,
    Delta/(16U^2)<epsilon<=Delta/(8U^2).                  (2)

The words "on the cap" in the first inequality matter: a may vanish or change sign outside it. No positivity of a outside the cap is needed.

## 2. The whole-source denominator improvement

For EVERY original lattice word, including words outside the declared cap, q/Delta is an integer, S and L are integers, and c is an integer. Since M and E are powers of two,

    Q(x)/Delta=q(x)/Delta+a(y(x))^2/E belongs to Z[1/2].  (3)

Thus the construction introduces no odd denominator in normalized word energies. This statement concerns Q/Delta; Delta may itself have odd numerator or denominator. It does not assert that the ordinary-coordinate polynomial coefficients of q/Delta are integral, or that the complete mixed coefficient module has lost all odd arithmetic structure. The potentially large dyadic fine-code denominator remains present.

## 3. Every-draw injectivity and exact readout

Balanced-base uniqueness makes L injective on integer points of [-R,R]^N. If two such points have the same a, their integer S-values differ by less than1/8, hence agree; their L-values then agree, so the points agree. The perturbations in(2) lie in (0,Delta/8). Different original q-grades therefore cannot have equal Q-values, and within one grade positivity of a makes equality of a^2 equivalent to equality of a. Thus Q is injective on all original words in the declared cap, for EVERY draw of w.

For any rational proposed value b>=0, set q_b=Delta floor(b/Delta) and t=(b-q_b)/epsilon. Require t to be a positive rational square, testing its reduced numerator and denominator by exact integer square roots, and take its positive root s. Require M(s-c) to be an integer; its centered remainder modulo M must be the proposed L-code. Decode that remainder into exactly N balanced-base A digits, require every digit in [-R,R] and zero remaining quotient, and invert the reading map. Verify original lattice/image membership, q<=C0, q=q_b and Q=b exactly, and discard zero when the application asks for nonzero words. All false proposals are rejected unless they actually attain b in the original cap; at most one attaining word is returned. This proof uses |L|<M/16, not equality in the original unrounded definition of M.

The procedure has polynomial bit cost in N, log R, the ORIGINAL written chart/metric/cap/grade height, and the proposed value's height. It has no loop of numerical length M or E. It applies to rational roots supplied by the already priced rational-coordinate content-gcd readout, but supplies no such roots or annihilating equation itself.

## 4. Isolation probability and the retained first-word gap

For any fixed nonempty subset of the integer box, freeze all weights except w_i. The least score at each possible i-th coordinate gives at most2R+1 affine lines of distinct slopes. Their lower envelope has at most2R breakpoints, so at most2R integer choices of w_i tie two optimal coordinate values. A nonunique global optimum entails such an event for some i. The union bound over N coordinates, each sampled from4NR possibilities, gives probability at least1/2 of a unique coarse-score minimum. This argument neither lists the subset nor identifies successful draws.

Apply it to the set of all nonzero original q-minima, assuming C0 contains that set. On a successful draw every other q-minimum has S at least one larger. Fine-code differences have magnitude less than1/8, so its a-value is more than7/8 larger. Since both a-values exceed1, its a-square is more than one larger, giving a Q-gap greater than epsilon. Every larger original q-grade is at least mu+Delta, whereas the winning Q-value is below mu+Delta/8. Because Q>=q globally, words outside the cap cannot invalidate the comparison. Therefore the global first nonzero Q-value has next-word gap

    gap>=epsilon>Delta/(16U^2).                         (4)

On every draw the fine code still picks a unique original q-minimum; only the quantitative gap guarantee needs the successful coarse isolation event. In the nonempty minimum setting C0>=Delta, so Q_min<C0+Delta/8<=9C0/8. Consequently a successful draw also has

    gap/Q_min>Delta/(18U^2 C0).                         (5)

There is no claim of an inverse-polynomial relative gap when C0/Delta or the numerical R is exponentially large. The displayed bound retains those actual parameters.

## 5. Cost, inherited acquisition and scope

The rounding changes M and E by factors less than two. Their bit lengths are O(N log(2R)) and O(log(2U)), respectively; they are acquired by integer bit-length comparisons. Also Smax<=4N^2R^2 and U<=8N^2R^2+3. Sampling, writing Q and every false-value test retain a fixed polynomial exponent on the ORIGINAL input height. In the published canonical-unitary chart, N=n, R=8192n^4 and C0/Delta=n^O(1); its already acquired distribution therefore retains an inverse-polynomial good-draw gap and the same expected quantum quasipolynomial chart cost. No new chart theorem is used here. On arbitrary written charts, only the parameter-dependent guarantees above are asserted.

Prior credit: [COARSE_SCORE_FINE_CODE_QUADRATIC_ISOLATION](COARSE_SCORE_FINE_CODE_QUADRATIC_ISOLATION.md) supplies the acquired chart composition, score isolation and fine-code decoder; [ISOLATED_QUADRATIC_VALUE_READOUT](ISOLATED_QUADRATIC_VALUE_READOUT.md) supplies the rational content-root interface. The present modification is the power-of-two choice in(1), with its whole-source arithmetic consequence(3) and adjusted explicit constants. The complete affine [ONE-quadratic value-acquisition](QUADRATIC_AND_READING_VALUE_MODULES.md) and [moment interfaces](AFFINE_ISOLATED_QUADRATIC_NORM_CYCLE_MOMENTS.md) remain applicable to this rational Q with their existing costs.

A first-WORD gap and exactly decodable Q-values do not imply a strict continuous polynomial-norm margin, an inexpensive annihilator, or successful mixed Q/W support selection. In particular(3) removes odd denominators introduced by the encoding; it does not make the remaining dyadic depth harmless, and it does not prove the global minimum is captured by an acquired equation.

Review record: all four full private and final repository-copy reviews through (5), Sections1--5 PASS. Mathematical body and citations are frozen after all four final reviews. Promotion changes only portable links and review metadata; no mathematical execution or continuous certificate-margin claim is introduced.
