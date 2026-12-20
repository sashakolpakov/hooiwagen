# Original carry chambers and compatible polynomial metrics

Alexander Kolpakov — Advent 2026

Working Chapter 43, 11 December 2026.

An equation can be useful without describing the entire lattice. It is enough that it vanish on a region containing an original shortest word and admit a complete recovery algorithm there. This chapter constructs such regions and the polynomial metrics used to test them.

For a unary marked lattice, the compact frame of Chapter 42 and one short dual word give a finite, input-built bank of carry chambers. With declared confidence, one chamber contains exactly one original shortest word after fixing its root rotation. The construction produces the bank without identifying its occupied member. Each chamber is an explicit rational rectangle.

We then acquire polynomial metrics in two ways. Rectangle moments are exact rational expressions. Intersecting the rectangle with the original energy ball instead gives a convex body; a finite classical volume procedure acquires one compatible number-field metric for that body with a stated error probability. Both metrics act on an explicitly acquired lattice of polynomials integral on the whole original source. A strict canonical-slope test turns them into equations, and in a univariate bank ordinary number-field factorization gives every original word in the tested region.

The formation and metric constructions are unconditional operations with charged costs. Original minimum recovery additionally requires a nonzero equation on a first-bearing member of the bank. Singleton occupancy does not establish that slope condition. This is the only extra coverage premise in the recovery theorem below.

## 1. Original data and the composition theorem

Let \(n\ge2\) be dyadic,
\[
 K=\mathbb Q(\zeta_{2n}),\qquad R=\mathbb Z[\zeta_{2n}],
\]
and let \(I\) be an actual fractional \(R\)-ideal with its original positive rational invariant metric \(q_I\). A first word is a nonzero word minimizing this original squared norm. Let \(\mu(I)\) denote that minimum.

The coefficient norm on \(K\) is
\[
 q_0(z)=\frac1n\operatorname{Tr}_{K/\mathbb Q}(z\bar z).
\]
Its ordinary power basis is orthonormal. A nonzero frame \(F\in I\) gives
\[
 V=F^{-1}I\supseteq R,\qquad
 Q=[I:FR]^{1/n},\qquad q_F(u)=q_I(Fu).
 \tag{43.1}
\]
Here \(Q\) is the geometric mean of the index, not the index itself. Every objective comparison below uses \(q_F\).

Fix a rational confidence parameter and a paid degree bound \(T\). Supply a rational upper energy \(U\ge\mu(I)\); the norm of any known nonzero original word is one possible choice. No exact value of \(\mu(I)\) is needed to form the reference bodies.

**Composition theorem.** One can form a finite bank of pairs \((F,c)\), where \(c\) is a positive half-integer, with these properties.

1. Every member has the exact inverse (43.1), and every original first remains an actual word in its coordinates.
2. With declared confidence, some member has exactly one original first in its normalized carry-one chamber.
3. On every member, empty or occupied, one can acquire the global integer-valued coefficient lattice for a written polynomial span of degree at most \(T\), and either an exact rectangle metric or a bounded-error compatible upper metric for its intersection with \(q_F\le U\).
4. For the span \(1,X,\ldots,X^T\), every nonzero polynomial in the specified strict canonical prefix gives a complete finite list of the source words in that region. Testing all roots and all bank members returns an original first if a first-bearing member has a nonzero prefix.

The last condition is measured on the acquired metric. It is not implied by item 2. A failed test declines; it is not a certificate that the original source has no first word.

The proof separates the arithmetic bank, the continuous reference measure and the integral coefficient lattice. In particular, it never acquires a lattice of values on an unknown finite first shell.

## 2. Integer readings isolate a first without enumerating firsts

The unary case of [Chapter 42](COMPACT_CANONICAL_FRAMES_AND_JOINT_FOURIER_EQUATIONS.md) supplies a verified \(F_0\in I\) with polynomial numerical \(Q_0=[I:F_0R]^{1/n}\), at a chosen scale such that
\[
 q_0(x/F_0)\le \tfrac14
 \quad\text{for every original first }x.
 \tag{43.2}
\]
Choose an integer \(Q_0\le P_0\le2Q_0\). The coefficient dual \(V_0^*\), where \(V_0=F_0^{-1}I\), is an actual ideal contained in \(R\), of squared determinant scale \(Q_0^2\).

The proved short-word construction of [Chapter 35](MODULE_GAUSSIAN_PREPARATION_AND_INDEPENDENT_SHORT_VECTORS.md) acquires and verifies a nonzero
\[
 v\in V_0^*,\qquad \|v\|_0\le H:=2000nP_0.
 \tag{43.3}
\]
Its bounded failure clock is charged separately. The readings
\[
 \ell_i(z)=\langle z,\zeta^iv\rangle_0
          =\operatorname{coeff}_0(z\bar v\zeta^{-i}),
 \qquad 0\le i<n,
 \tag{43.4}
\]
are integers on \(V_0\). They distinguish all its words, because the rotations of nonzero \(v\) span \(K\). On the unknown finite set
\[
 S=\{x/F_0:x\text{ is an original first}\}
\]
they lie in \([-B,B]\cap\mathbb Z\), where \(B=\lceil H/2\rceil\).

We use the following elementary isolation lemma. If finitely many objects have distinct integer reading vectors in \([-B,B]^n\), give them arbitrary fixed real biases \(b(z)\). For independent uniform integers \(a_i\in[-R_0,R_0]\), the score
\[
 L_a(z)=b(z)-\sum_i a_i\ell_i(z)
\]
fails to have a unique maximum separated by at least \(\Delta\) with probability at most
\[
 \frac{2nB(\lfloor2\Delta\rfloor+1)}{2R_0+1}.
 \tag{43.5}
\]
To prove this, condition on all weights except \(a_i\), and maximize within each attained reading group. The resulting functions of \(a_i\) are lines of distinct integer slopes. Their upper envelope has at most \(2B\) breakpoints. A different group within \(\Delta\) of the winning line forces \(a_i\) within \(\Delta\) of a breakpoint: moving toward the two lines' intersection travels less than \(\Delta\), and an envelope change must occur before the competing line overtakes. Each such interval contains at most \(\lfloor2\Delta\rfloor+1\) integers. Distinct near-maximal objects differ in some reading, so union over \(i\) proves (43.5). No envelope is computed.

Take
\[
 \Delta=32,\quad R_0=2^{16}nB,\quad
 g=\sum_i a_i\bar v\zeta^{-i},\quad
 L_0=256nR_0H.
 \tag{43.6}
\]
The isolation failure is below \(1/512\). To sample a weight, draw from a register of \(\lceil\log_2(2R_0+1)\rceil\) bits and accept values in \(\{0,\ldots,2R_0\}\), translating by \(-R_0\). Each trial accepts with probability greater than one half. At most \(\lceil\log_2(512n)\rceil\) trials per coordinate give another total failure at most \(1/512\); conditional on the clocks succeeding, the weights are still independent and uniform.

The signed rotation matrix has squared row norms \(q_0(v)\). Centering the weights therefore gives
\[
 \mathbb E g_j^2\le R_0^2H^2,\qquad
 \mathbb E\|g\|_1\le nR_0H.
\]
Reject if \(\|g\|_1>L_0\), at cost at most \(1/256\). This exact norm test need not be independent of isolation.

Choose the least power of two \(M\ge16L_0^2\), before the weights are drawn, and set
\[
 F=F_0(M+g).
 \tag{43.7}
\]
Every accepted \(M+g\) is nonzero at every embedding. Moreover
\[
 (M-L_0)Q_0\le Q\le(M+L_0)Q_0.
 \tag{43.8}
\]
Thus the new geometric-mean index is polynomial numerical, with a larger fixed exponent than the sharp Chapter 42 construction.

Use the fixed bias \(b(z)=M\operatorname{coeff}_0(z)\) in the isolation lemma. The exact identity
\[
 M^2\operatorname{coeff}_0\!\left(\frac z{M+g}\right)
 =\operatorname{coeff}_0(Mz-zg)
   +\operatorname{coeff}_0\!\left(\frac{zg^2}{M+g}\right)
 \tag{43.9}
\]
has remainder at most \(1/16\), uniformly over \(S\): its absolute value is bounded by
\(\|z\|_0L_0^2/(M-L_0)\le L_0^2/M\).
On the joint good event, the new constant coefficient has a unique maximum with gap greater than \(31/M^2\). The total omitted probability is at most
\[
                  1/512+1/512+1/256=1/128.
 \tag{43.10}
\]

## 3. From the isolated coefficient to a rational chamber

Write \([u]_R\) for coefficientwise reduction into \([-1/2,1/2)\). Root invariance of the original first shell means its largest positive constant coefficient equals its largest absolute coefficient at any position. Let this maximum, after (43.7), be \(t>0\). Then \(t\le1/M\), while every competing normalized coefficient is smaller by more than \(31/M^2>8t^2\).

Choose the half-integer immediately preceding \(1/(2t)\); if that endpoint is itself a half-integer, choose the preceding one a full unit earlier. At this \(c\), the isolated word \(u_*\) satisfies
\[
 cu_*\in[-1/2,1/2)^n,\qquad
 (c+1)u_* -[(c+1)u_*]_R=1.
 \tag{43.11}
\]
The coefficient gap prevents any other normalized first from crossing at that step. Indeed \(c+1\le1/(2t)+1\), and a competing absolute coefficient \(s<t-8t^2\) satisfies \((c+1)s<1/2\). The maximizing coefficient reaches \(1/2\) and remains below \(3/2\), since \(t\le1/M<1\). The half-open convention includes a positive lower-boundary crossing and excludes a preceding equality. Negative rotations need not cross at the same step.

The chamber in (43.11) is exactly
\[
 \frac1{2(c+1)}\le u_0<\frac1{2c},\qquad
 -\frac1{2(c+1)}\le u_i<\frac1{2(c+1)}\quad(i>0).
 \tag{43.12}
\]
It contains exactly one original first on the good event. It has the same singleton intersection with the unknown closed minimum ball, since zero is excluded.

The algorithm does not calculate \(t\). Every nonzero \(u\in V\) satisfies \(q_0(u)\ge Q^{-2}\), by ideal containment and AM–GM. Hence its largest coefficient is at least \(1/(\sqrt n Q)\). The complete required menu is therefore contained in
\[
 c=j-\tfrac12,\quad
 1\le j\le\left\lceil n(M+L_0)P_0/2\right\rceil+2.
 \tag{43.13}
\]
This is a polynomial numerical bank. Bounded repetitions reduce (43.10), together with the separately allocated preparation failures, to any declared confidence. The occupied member remains unrecognized.

The complete formation proof is the [singleton-chamber companion](../research-audits/global-unconditional-audit-2026-12-06/BIASED_INTEGRAL_ISOLATION_AND_SINGLETON_FIRST_SHELL_CHAMBERS.md).

## 4. Two reference measures on the original region

Close the intervals in (43.12), obtaining a rational box \(B_c\). Closing a box preserves its volume moments and safely includes boundary lattice words. Exact physical membership at the end still uses (43.12).

For a complex polynomial of total degree at most \(T\), product Legendre orthogonality gives
\[
 |P(x)|^2\le A_{\rm box}\,\mathbb E_{B_c}|P|^2,\qquad
 A_{\rm box}=\sum_{|\alpha|\le T}\prod_i(2\alpha_i+1)
       \le3^T\binom{n+T}{T}.
 \tag{43.14}
\]
Indeed the normalized tensor Legendre basis has squared value at most
\(\prod_i(2\alpha_i+1)\); Cauchy–Schwarz gives the sum. This bound is independent of the side widths. Each coordinate moment is exactly
\[
 \mathbb E_{[\ell,h]}x^j
       =\frac{h^{j+1}-\ell^{j+1}}{(j+1)(h-\ell)}.
 \tag{43.15}
\]

Alternatively retain the original energy in the reference body:
\[
                 C=B_c\cap\{x:q_F(x)\le U\}.
 \tag{43.16}
\]
For every compact convex body with interior,
\[
 |P(x)|^2\le A_{\rm vol}\,\mathbb E_C|P|^2,\qquad
                 A_{\rm vol}=\binom{n+T}{T}^{\!2}.
 \tag{43.17}
\]
Here is the dimension-dependent constant. On \([0,1]\) with probability density \(nt^{n-1}\), the endpoint reproducing sum for degrees \(0,\ldots,T\) is
\[
 \sum_{j=0}^T\frac{n+2j}{n}\binom{n+j-1}{j}^{\!2}
          =\binom{n+T}{T}^{\!2}.
\]
The equality telescopes; orthogonality follows by integrating the Rodrigues expression
\[
 \frac{1}{j!\,t^{n-1}}\frac{\mathrm d^{\,j}}{\mathrm d t^{\,j}}
 \bigl[t^{n+j-1}(t-1)^j\bigr].
\]
For a point \(x\in C\), disintegrate volume into rays from \(x\). Convexity makes each ray an interval, and its scaled radial law is \(nt^{n-1}dt\). Applying the endpoint inequality on each ray proves (43.17), also at boundary points.

Neither inequality is an assertion about the number or distribution of lattice words. The [rectangle proof](../research-audits/global-unconditional-audit-2026-12-06/RECTANGULAR_CARRY_CHAMBERS_EXACT_METRICS_AND_INTEGRAL_POLYNOMIAL_PREFIXES.md) and [convex point-factor proof](../research-audits/global-unconditional-audit-2026-12-06/CONVEX_BODY_POINT_FACTORS_AND_COMPATIBLE_HOMOGENEOUS_CAP_GRAMS.md) give the complete derivations.

## 5. The actual integral coefficient lattice

Choose a written \(K\)-linear polynomial span of total physical degree at most \(T\), remove formal identities, and retain a basis \(f_1,\ldots,f_u\) with exact polynomial lifts. Let \(b_1,\ldots,b_n\) be an actual ordinary basis of \(V\).

For a polynomial \(P\), substitution \(x=\sum b_i z_i\) and the multivariate Newton identity show
\[
 P(V)\subseteq R
 \quad\Longleftrightarrow\quad
 P\!\left(\sum_i b_i\beta_i\right)\in R
 \quad\text{for all }\beta_i\ge0,\ |\beta|\le T.
 \tag{43.18}
\]
The differences at zero are integral combinations of these simplex values, and the binomial polynomials are integral on all integers, including negative ones.

Form the evaluation matrix \(E\) on these \(N_{\rm val}=\binom{n+T}{T}\) actual source words. The simplex is unisolvent, so \(E\) has full \(K\)-column rank after the formal quotient. The full module is
\[
                   \Lambda=\{a\in K^u:Ea\in R^{N_{\rm val}}\}.
 \tag{43.19}
\]
Select an invertible row submatrix \(E_0\), write \(b=E_0a\in R^u\), and impose the remaining rational congruences on \(b\) by HNF. Pull back by \(E_0^{-1}\). This acquires an actual lattice basis and its \(R\)-action. No finite-shell saturation is used.

For the box, (43.15) gives the exact compatible Hermitian form
\[
                    H_{ij}=\mathbb E_{B_c}\bar f_i f_j\in K.
 \tag{43.20}
\]
The same physical box is used at every embedding. Formal independence and the nonempty interior imply positivity at every place.

## 6. Acquiring a metric on the original energy cap

Write \(q_F(x)=x^{\mathsf T}G_Fx\) in the actual coefficient coordinates. For (43.16), first minimize \(q_F\) over \(B_c\) by exact rational convex quadratic programming, obtaining \(p\).

- If \(q_F(p)>U\), discard the empty body.
- If \(q_F(p)=U\), strict convexity gives the singleton body \(\{p\}\). Test \(p\) directly against \(V\), the half-open chamber and the original objective.
- If \(q_F(p)<U\), acquire a rational inner ball and use the following finite volume construction.

For clarity, put \(\Delta=U-q_F(p)>0\), let \(b\) be the box midpoint, and take
\[
 t_0=\min\left(\tfrac12,\frac{\Delta}{4(1+q_F(b))}\right),
 \qquad z=(1-t_0)p+t_0b.
\]
If \(L\ge\max(1,\|G_F\|_{\rm op})\) and \(R_0\ge\max(1,\sup_{B_c}\|x\|)\) are rational bounds, then
\[
 r=\min\left(1,\frac{t_0\min_i(h_i-\ell_i)}4,
                \frac{\Delta}{4L(2R_0+1)}\right)
 \tag{43.21}
\]
gives \(B_2(z,r)\subset C\). Convexity leaves energy slack at \(z\), and the last term controls its variation throughout the ball. All relevant logarithmic radii and slacks have polynomial written height. The same construction applies to every subbox below.

Write \(A=A_{\rm vol}\). The volume metric \(H_\sigma=\mathbb E_C[\bar f_i f_j]_\sigma\) need not have entries in \(K\). Nevertheless one can acquire a single \(K\)-Hermitian upper form. No least-eigenvalue estimate is needed.

Endpoint Markov on the two segments from \(x\) to \(z\pm rv\) gives
\[
 |D_vP(x)|\le\frac{2T^2}{r}\sup_C|P|.
\]
Together with (43.17), this shows that feasible points a distance \(\eta\) apart have evaluation outer products differing, relative to \(H_\sigma\), by at most
\[
                         4T^2A\eta/r.                 \tag{43.22}
\]
Thus cells of diameter at most \(r/(1024T^2A)\) suffice. The case \(T=0\) is constant and is handled directly.

Bisect each box coordinate \(L_{\rm cell}\) times to achieve that diameter, and put \(d_{\rm cell}=nL_{\rm cell}\). Only individual paths are explored. At each node exact quadratic programming identifies the positive-volume children. For such children, the standard classical relative-volume algorithm supplies numerical volume estimates with relative accuracy
\[
 \epsilon_{\rm vol}=\frac1{2^{14}A\max(1,d_{\rm cell})}.
 \tag{43.23}
\]
Round the resulting selection probability to a dyadic probability within \(\epsilon_{\rm vol}\). Replace invalid numerical estimates by any fixed positive fallback and charge them to the estimator-failure event. Exact geometric checks still ensure that every reached leaf has a rational feasible representative.

The ideal finite distribution chooses cells according to their volume; it is used only in the proof. Replacing an inaccurate volume estimate by its true value defines an auxiliary process with independent seeds across samples. Its path law is within \(1/(1024A)\) in total variation of the ideal finite law. This comparison is between two finite distributions, not between a rational atomic law and continuous volume.

Take
\[
 s=\left\lceil2^{14}A
       \left(1+\left\lceil\log_2(8nu/\delta_{\rm met})\right\rceil\right)
       \right\rceil.
 \tag{43.24}
\]
For a rational feasible \(y\), write \(Q(y)=[\bar f_i(y)f_l(y)]_{i,l}\), an exact matrix over \(K\). At most \(2sd_{\rm cell}\) volume calls occur. Give each its conditional failure budget
\(\delta_{\rm met}/(16s\max(1,d_{\rm cell}))\). The total coupling failure is at most \(\delta_{\rm met}/8\). The pointwise bound \(Q(y)\preceq AH_\sigma\), (43.22), and matrix Chernoff give, simultaneously at every embedding,
\[
 \tfrac34H_\sigma\preceq\sigma(\widehat H)
                    \preceq\tfrac54H_\sigma,
 \qquad
 \widehat H=\frac1s\sum_{j=1}^s
                [\bar f_i(y_j)f_l(y_j)]_{i,l},
 \tag{43.25}
\]
outside total failure below \(\delta_{\rm met}\). Every \(y_j\) is a feasible rational point. Hence the exact field matrix \(H_+=\tfrac43\widehat H\) satisfies
\[
          H_\sigma\preceq\sigma(H_+)\preceq\tfrac53H_\sigma.
 \tag{43.26}
\]
Its positivity is checked exactly. That check does not certify the comparison (43.26); the latter retains its explicitly allocated probability.

The imported classical primitives are exact rational convex quadratic programming, relative convex-volume approximation with finite weak-membership arithmetic, and matrix Chernoff concentration. Their exact interfaces, primary references and all adaptive budgets are recorded in the [finite-volume companion](../research-audits/global-unconditional-audit-2026-12-06/FINITE_VOLUME_SAMPLING_AND_COMPATIBLE_POLYNOMIAL_GRAMS_ON_ORIGINAL_CAPS.md). This construction samples the continuous reference body through finite cells; it samples no physical lattice word.

## 7. Canonical equations and complete original-word recovery

Use (43.20) with \(A_{\rm box}\), or (43.26) with \(A_{\rm vol}\), on the actual lattice (43.19). The [canonical-filtration algorithm](EXACT_CANONICAL_FILTRATIONS_BY_ELEMENTARY_MODIFICATIONS.md) computes the complete prefix with squared constituent slopes strictly below \(1/A\).

Every polynomial in that prefix vanishes on every actual word of \(V\) in the reference region, on the metric-confidence event. For a first semistable term of squared scale \(\lambda<1/A\), suppose evaluation at a protected word is nonzero. Quotient by its saturated kernel. Semistability bounds the rank-one quotient scale above by \(\lambda\); the point inequality bounds the nonzero integral image ideal's scale by \(A\lambda<1\). An integral ideal contained in \(R\) has scale at least one, a contradiction. Evaluation descends to the orthogonal quotient without increasing its norm, so the same argument applies successively to the entire prefix.

For the univariate span \(1,X,\ldots,X^T\), choose any nonzero lifted polynomial in a nonzero prefix. Classical number-field factorization lists all its \(K\)-roots, at most \(T\). Check each against \(V\), (43.12), \(q_F\le U\) when imposed, and any other written original filters. Discard zero, return \(Fu\), and compare original norms.

On an occupied branch the polynomial cannot be a nonzero constant. On an empty branch a constant simply returns no roots. All returned candidates are genuine source words, even on a failed metric-confidence event. Correct minimum recovery follows when at least one first-bearing branch has a nonzero prefix and all allocated confidence events hold. If only a general multivariate span is supplied, its finite original-word recovery algorithm must be separately specified and charged.

## 8. The separate exact-grade sphere comparison

The volume construction allows arbitrary mixed degrees. A different, sometimes sharper comparison applies on a prescribed original sphere \(q_F=B>0\), with Gaussian-induced angular measure on a linear cap.

For a homogeneous polynomial of degree \(T\),
\[
 A_{\rm sph}=\frac{n}{n+2T}\binom{n+T}{T}^{\!2}
 \tag{43.27}
\]
is a point factor independent of angular cap height. For a cap contained in a hemisphere, its radial cone intersected with the ball is convex, and homogeneous radial integration contributes precisely \(n/(n+2T)\) to (43.17). For a larger cap, antipodal symmetry and the full-sphere reproducing dimension give the same bound. The constant case is exact.

A bank with degrees of one parity has the same sphere values as its homogeneous lift
\[
 \widetilde f=\sum_{j\equiv T\ (2)}
                    (q_F/B)^{(T-j)/2}f_j.
 \tag{43.28}
\]
Its original sphere Gram and integral evaluations are unchanged. For mixed parity, replace the metric by the sum of the separate even and odd Grams and use \(2\max(A_{\rm sph,e},A_{\rm sph,o})\). This split metric has its own determinant; cancellation in the original mixed metric may make the two very different.

This sphere branch uses the already acquired sphere-identity quotient and coefficient-image lattice of the [compatible spherical-cap construction](../research-audits/global-unconditional-audit-2026-12-06/ISOLATED_SPHERICAL_CAP_COMPATIBLE_GRAM.md). This inherited arithmetic interface retains its \(n\ge4\) hypothesis; the geometric point factor itself holds for \(n\ge2\). Its selected finite-counter moment interface gives a compatible upper form within factor \(3/2\). It is not identified with the global formal module (43.19). The degree, selected rank, moment counters and prescribed-grade coverage remain charged as in the [homogeneous-cap companion](../research-audits/global-unconditional-audit-2026-12-06/CONVEX_BODY_POINT_FACTORS_AND_COMPATIBLE_HOMOGENEOUS_CAP_GRAMS.md).

## 9. Costs, implementation boundary and final scope

Let \(\beta\) include the original source, frame, actual basis, polynomial expansion, energy and interval data, and all supplied parameters. Exact expansion, simplex acquisition, rectangle moments and the finite volume construction cost
\[
 (n+T+u)^{O(T+1)}
             \operatorname{poly}(\beta,\log(1/\delta_{\rm met})).
 \tag{43.29}
\]
The volume algorithm has polynomial numerical dependence on the inverse relative accuracy in (43.23), hence on \(A d_{\rm cell}\). That factor is retained in (43.29), not replaced by its logarithm. Thin boxes and energy slacks enter the number of precision bits; there is no loop of numerical length \(1/r\) or \(1/\Delta\).

The coefficient module has native rank \(u\). Its generic canonical-filtration clock is
\[
 \exp\!\bigl(O(u^4\log^2(2n)+u^8)\bigr)
                      \operatorname{poly}(\text{acquired height}).
 \tag{43.30}
\]
Fixed \(T,u\) therefore give strict quasipolynomial total work. If \(T=O(\log n)\), the classical acquisition remains strict quasipolynomial, but the univariate rank \(u=T+1\) still pays (43.30).

The frame and short-dual preparation use the developed quantum algorithms of Chapters 31, 35 and 42. The additional integer isolation, chamber enumeration, normal forms, rectangle moments, convex quadratic programming, volume sampling and factorization are classical. Canonical-prefix extraction is a second quantum stage with the explicit rank cost (43.30). These are repeated, separately budgeted invocations, not one quantum call. A supplied verified frame and short dual word remove the first preparation calls, not this later prefix cost.

All bank members and all false root branches are charged. An adaptive bounded portfolio allocates one global error budget across frame acquisition, metric estimation and filtration calls. Coherent compilation under [Chapter 32](COHERENT_EQUATION_ACQUISITION_AND_FINITE_ORIGINAL_WORD_READOUT.md) requires its separate finite-output and error contracts; no new coherent volume-sampler claim is needed here.

The resulting theorem acquires a geometrically isolated region, a continuous cap-sensitive metric, an actual global integral coefficient module, and a complete univariate terminal. It leaves one concrete requirement: a first-bearing branch must yield a nonzero strict prefix. No finite-shell evaluation lattice, occupied branch, or protecting tensor metric is supplied implicitly.

## 10. Extensions: fixed-rank chambers and scalar packing

The unary development above separates the geometric and arithmetic ideas. Two extensions now remove its rank restriction in different places. First, a matrix perturbation isolates a complete original word at every fixed native rank. Second, injective scalar packing gives the same coefficient-module and root-recovery construction for every ordinary rational lattice. The latter extension needs no mark on the source; it constructs a mark on the polynomial coefficient lattice.

### 10.1. A singleton chamber at every fixed native rank

Let the source have native rank \(r\) over \(K\), and write \(d=rn\). Chapter 42 gives an actual frame \(F_0:R^r\to L\) for which
\[
 V_0=F_0^{-1}L\supseteq R^r,\qquad
 Q_0=[V_0:R^r]^{1/d}=n^{O_r(1)},\qquad
 \|F_0^{-1}x\|_0^2\le\tfrac14
 \quad(x\text{ an original first}).                  \tag{43.31}
\]
Choose an integer \(Q_0\le P_0\le2Q_0\). The actual coefficient dual \(V_0^*\subseteq R^r\) has covolume \(Q_0^d\). Every sublattice of it has an integral positive Gram, so its covolume is at least one. Its first canonical length scale is therefore at least one, and monotonicity gives the same lower bound for every constituent. Their product, counted with ordinary-rank multiplicity, is \(Q_0^d\). A nonzero constituent has ordinary rank at least \(n\); consequently the last length scale satisfies
\[
                   \eta_{\det}(V_0^*)\le Q_0^r.        \tag{43.32}
\]
Chapter 35, Section 8, can thus be called at the explicit rational parameter \(P_0^r\). It returns and verifies \(r\) vectors \(v_1,\ldots,v_r\in V_0^*\), independent over \(K\), with \(\|v_j\|_0\le H:=2000dP_0^r\), or reports a failure under its bounded confidence contract. The calls have native rank at most \(r+1\). This is a last-scale acquisition, not an assumption that a short ordinary basis has been supplied.

The \(d\) readings
\[
 \ell_{j,i}(z)=\langle z,\zeta^iv_j\rangle_0
 =\operatorname{coeff}_0\!\left(
          \sum_{l=1}^r z_l\bar v_{j,l}\zeta^{-i}\right)
 \quad(1\le j\le r,\ 0\le i<n)                         \tag{43.33}
\]
are integral and jointly injective. On the unknown first set their absolute values are at most \(B=\lceil H/2\rceil\). Apply the already proved isolation lemma with these \(d\) readings, \(\Delta=32\), and \(R_0=2^{16}dB\). For independent symmetric integer weights \(a_{j,i}\), set
\[
 g_l=\sum_{j,i}a_{j,i}\bar v_{j,l}\zeta^{-i},\qquad
 L_0=256r^2nR_0H.
\]
Every coefficient of \(g\) has variance at most \(rR_0^2H^2\), so \(\mathbb E\|g\|_1\le rnR_0\sqrt rH\). The exact test \(\|g\|_1\le L_0\) fails with probability at most \(1/256\). Bounded weight sampling and isolation each lose at most \(1/512\), exactly as in Section 2.

Fix the least power of two \(M\ge16L_0^2\) before drawing the weights. Put
\[
 B_g=e_1g,\qquad A=MI_r+B_g,\qquad F=F_0A,
 \qquad V=A^{-1}V_0.                                  \tag{43.34}
\]
Coefficient convolution and each embedding have operator norm at most \(\|g\|_1\). On an accepted row, \(A\) is invertible, its singular values lie between \(M-L_0\) and \(M+L_0\), and \(R^r\subseteq V\). Hence the new geometric-mean index lies between \((M-L_0)Q_0\) and \((M+L_0)Q_0\). The exact inverse and original form \(q_L(Fu)\) are retained.

The matrix need not be symmetric. The exact identity
\[
 M^2A^{-1}=MI_r-B_g+B_g^2A^{-1}                        \tag{43.35}
\]
shows that its first constant coefficient equals the score with fixed bias \(M\operatorname{coeff}_0(z_1)\), up to error at most
\(L_0^2/[2(M-L_0)]\le1/16\). Thus a unique complete original word maximizes that coefficient, with gap greater than \(31/M^2\). All transformed firsts have norm at most \(1/M\). Root invariance identifies this maximum \(t\) with the largest absolute coefficient in the first track, and comparison with the distinct negative word gives
\[
           \frac{31}{2M^2}<t\le\frac1M,
           \qquad \frac{31}{M^2}>8t^2.                 \tag{43.36}
\]
This argument remains valid when first-track projection has a kernel: injectivity was supplied by all the readings in (43.33).

Use the half-integer choice of Section 3 on the first track alone. The bank \(c=j-\tfrac12\), \(1\le j\le\lceil M^2\rceil\), contains a chamber in which \(cu_1\) is centered and \((c+1)u_1\) has carry exactly \(1\). Give the other tracks the closed coefficient bounds \([-1/M,1/M]\), which retain all firsts. The unique score distinguishes complete words, so only one original first lies in this chamber. Closing its reference box is harmless; the final decoder applies the exact half-open carry test. Conditional on verified preparation, the three formation losses sum to at most \(1/128\); repetitions and preparation failures have separate budgets. At fixed \(r\), all these constants and the complete chamber bank are polynomial numerical, with fixed polynomial dependence on original binary height. The [fixed-rank formation proof](../research-audits/global-unconditional-audit-2026-12-06/SINGLETON_CARRY_CHAMBERS_AT_EVERY_FIXED_NATIVE_RANK.md) gives the full contract.

### 10.2. Pack the source additively, mark the coefficients

Now let \(L=B\mathbb Z^d\subseteq\mathbb Q^d\), \(d\ge2\), be any ordinary rational lattice with its unchanged positive rational form \(q\). Choose the least power of two \(N\ge d\), set \(K'=\mathbb Q(\eta)\), \(\eta=\zeta_{2N}\), and \(R'=\mathbb Z[\eta]\). The map
\[
 Y(x)=\sum_{i=0}^{d-1}\eta^i x_i,
 \qquad V=Y(L),\quad W=Y(\mathbb Q^d),\quad d\le N<2d
                                                               \tag{43.37}
\]
is rationally injective, with an exact coefficient inverse on \(W\). The objective remains \(q\) on the physical \(d\) coordinates. The source \(V\) need not be an \(R'\)-module, and is never enlarged to its ideal span.

For a marked source of rank \(r\) over \(K\), a particularly transparent packing uses the least power of two \(M\ge r\), \(N=Mn\), \(\eta^M=\zeta_{2n}\), and
\[
 Y(x_0,\ldots,x_{r-1})=\sum_{j<r}\eta^j x_j.
                                                               \tag{43.38}
\]
The physical coefficients occupy the distinct powers \(\eta^{j+Mi}\), \(j<r,i<n\), below \(N\). Thus the inverse is literal coefficient extraction. An exact \(K\)-chart is obtained by rational elimination on independent scalar orbits; a compact frame, if used, is separately paid. For fixed \(r\), \(M<2r\) is fixed. No source mark is needed for (43.37); the ordinary rank-one case is handled directly by its two signed basis vectors.

For numerical degree \(T\), the formal polynomials \(1,Y,\ldots,Y^T\) are independent over \(K'\): restriction to any rational line on which \(Y\ne0\) gives independent powers of one variable. This holds at every embedding. The actual coefficient module is
\[
 \Lambda_T=\{a\in(K')^{T+1}:P_a(v)\in R'
                  \text{ for every }v\in V\},\qquad
 P_a(X)=\sum_{j=0}^T a_jX^j.                            \tag{43.39}
\]
Multiplying all coefficients by an element of \(R'\) preserves output integrality. Thus \(\Lambda_T\) is an \(R'\)-module even though \(V\) is not. If an integer \(D_0\) clears the denominators of an actual ordinary basis of \(V\), it contains \(\bigoplus_{j=0}^TD_0^jR'\). Conversely evaluation at \(0,v,2v,\ldots,Tv\), for any nonzero basis word \(v\), embeds it in the inverse image of \((R')^{T+1}\) under an invertible Vandermonde matrix. It is therefore a full lattice of native rank \(u=T+1\).

Apply the Newton proof of Section 5 to the actual \(d\)-element ordinary basis of the additive source. The \(\binom{d+T}{T}\) simplex evaluations are necessary and sufficient for global integrality, and the same rational congruences and HNF acquire the full module, its scalar action by \(\eta\), and polynomial lifts. Source stability under \(R'\) has not entered this construction.

### 10.3. Original-cap metric, complete roots and separated costs

Supply a rational box in the physical \(d\) coordinates and a rational energy bound \(U\); use its intersection \(C\) with \(q\le U\). Empty and singleton bodies have the exact handling of Section 6, with zero explicitly discarded as an SVP candidate. On a body with interior, the point factor is
\[
 A=\binom{d+T}{T}^{\!2},
 \qquad |\sigma(P(Y(x)))|^2
       \le A\,\mathbb E_C|\sigma(P(Y))|^2.              \tag{43.40}
\]
Its dimension is \(d\), not the larger field degree \(N\). The finite-volume proof applies unchanged to the physical polynomials, except that its all-place union now has \(N\) embeddings. In (43.24) replace \(n\) by \(N\) and use \(u=T+1\); the cell depth uses \(d\) physical coordinates. Exact samples give one \(K'\)-Hermitian matrix with the same simultaneous \(H_C\preceq H_+\preceq(5/3)H_C\) confidence contract. Rectangle moments instead give an exact compatible metric and the corresponding physical-dimension rectangle factor.

On \(\Lambda_T\), multiplication by \(\eta\) is integral and isometric in the normalized trace metric. This supplies the marked input for canonical filtration. If one uses the maximal-real-subfield interface, the native rank is \(2u\); uniqueness makes its canonical terms stable under \(\eta\), recovering \(K'\)-linear terms. Evaluation at a fixed source word is an \(R'\)-linear map on coefficients into \(R'\). The argument of Section 7 therefore makes the entire strict prefix below \(1/A\) vanish on \(L\cap C\), although multiplication of that source word by \(\eta\) need not preserve \(L\).

A nonzero prefix polynomial has at most \(T\) field roots. Classical factorization lists them all. For each root \(z\), solve \(Y(x)=z\), reject \(z\notin W\), test \(B^{-1}x\in\mathbb Z^d\), and apply the original body, half-open chamber and nonzero tests. Compute the original \(q(x)\). Every nonzero actual word satisfying the final filters in the protected body is recovered on the declared correctness events; all other roots have a paid exact rejection. This is the complete scalar terminal of the [packing companion](../research-audits/global-unconditional-audit-2026-12-06/SCALAR_PACKING_ORIGINAL_CAP_GRAMS_AND_FIXED_RANK_WORD_READOUT.md).

Keep the physical dimension \(d\), field degree \(N\), and coefficient native rank \(u=T+1\) distinct. With all supplied chart, metric, body and parameter heights in \(\beta\), the classical bound and the separate filtration bound are
\[
 (d+N+T+1)^{O(T+1)}
       \operatorname{poly}(\beta,\log(1/\delta_{\rm met})),
 \qquad
 \exp\!\bigl(O(u^4\log^2(2N)+u^8)\bigr)
       \operatorname{poly}(\text{acquired height},
                          \log(1/\delta_{\rm fil})).     \tag{43.41}
\]
For fixed \(T\) and \(N<2d\), these give strict quasipolynomial cost in \(d\), with fixed polynomial dependence on original bit height. The fixed-native-rank specialization has \(d=rn\), \(N=O_r(n)\). Growing \(T\) retains the displayed rank cost. All bodies and preparation, volume and filtration failures share a declared global budget.

Injectivity also gives a useful necessary condition: a passing degree-\(T\) scalar polynomial forces \(|L\cap C|\le T\), including zero if present. A root-invariant marked cap containing a nonzero word contains its \(2n\) rotations, so a chamber or other restriction is essential for low degree. The fixed-rank singleton bank isolates one first at its actual minimum grade; it neither supplies that grade nor bounds the count in an arbitrary larger incumbent cap. In every extension, \(U\) is supplied and the nonzero strict-prefix condition remains a measured requirement.
