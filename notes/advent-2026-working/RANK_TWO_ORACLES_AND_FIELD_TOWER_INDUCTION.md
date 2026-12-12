# Rank-two oracles and induction along the real cyclotomic tower

**Alexander Kolpakov — Advent 2026**

**WORKING MANUSCRIPT CHAPTER — 10 December 2026.** This chapter develops the restriction-of-scalars construction and the recursive rank-two algorithms of primary Section 23. It proves their arithmetic, output correctness, conditional composition, and height-independent running-time recurrence. The recursion uses the oracle-parameterized Approx assembly theorem, not an already completed canonical-filtration algorithm. We state the exact part of that theorem needed here as a separate interface. The preceding [shape contraction](SHAPE_ERROR_POTENTIALS_AND_TWO_STAGE_CONTRACTION.md) and [Approx assembly](TWO_STAGE_APPROXIMATION_AND_CANONICAL_POLYGON.md) prove this interface.

The distinction is essential. The improvement chapter constructs an algorithm given a rank-two oracle at the same field. The present chapter constructs that oracle from Approx at a strictly smaller field, where the oracle is already available by induction. Find and the exact canonical recovery of primary Section 24 are subsequent clients and are not used in this construction.

## 1. The tower and the rank-two problem

For a power of two N let z be a primitive 4N-th root of unity and set

    E_N=Q(z+z^(-1)),       O_N=Z[z+z^(-1)],       [E_N:Q]=N.

Write tr_N=Tr_(E_N/Q)/N. The basis theta_0=1, theta_j=z^j+z^(-j), 1<=j<N, is orthogonal for tr_N(ab), with squared entries 1,2,...,2. A positive E_N-valued metric h on an actual O_N-module M gives the ordinary squared norm tr_N h. For native rank r, degree and slope satisfy

    covol(M)=2^(r(N-1)/2)exp(-N deg M),
    nd(M)=2^((1-1/N)/2)exp(-mu(M)),       mu(M)=deg M/r.             (1)

Here covolume is the square root of the ordinary Gram determinant and nd is its 1/(rN)-th power. We use squared metrics throughout; scaling h by a scalar a>0 decreases every slope by (1/2)log a.

The input to RankTwo_N is

    Pi=(O_N^2,g_(r,t)),
    g_(r,t)(z_1,z_2)=r(z_1-tz_2)^2+z_2^2/r,                       (2)

where r>0 is a power of two, t belongs to E_N, and kappa>=0 is specified by the power of two exp(2kappa). The determinant of (2) is one at every embedding, so deg Pi=0. The desired output is either

    h integral and positive,       (1/3)g<=h<=a_0(N)exp(2kappa)g,  (3)

or a saturated O_N-line ell in Pi with deg_g ell>kappa. No shortest vector is requested. Set

    Theta_0(N)=17N sqrt(log(2N^2)),
    a_0(N) a power of two in [C_a Theta_0(N)^4,4C_a Theta_0(N)^4], (4)

using a fixed certified upward approximation. The absolute integer C_a will be chosen in Section 7, independently of N and of the constants of the lower-field oracle.

All modules and maps are written with their actual coefficient ideals or ordinary attained bases. Positivity over a totally real field is tested by its rational trace form. Degrees are compared by rational norm products. These exact operations do not use an approximation to a logarithm at a decision boundary.

## 2. The precise Approx dependency

We separate the dependency from the proof of the tower. Let d be a power of two. The algorithm Approx_d with a supplied rank-two oracle is the algorithm of primary Construction 17.15, not the already-closed algorithm of Theorem 14.1.

**Rank-four Approx assembly contract.** On a written rank-four lattice (V,h') over O_d, with eta=1, it has the following properties.

1. Every terminating execution, for every sampling oracle and every supplied rank-two oracle, returns a chain of saturated submodules from 0 to V, a positive integral form F', and a positive rational a. If Y is the first nonzero returned chain term, then

       (3a/40)h'<=F'<=(a/4)h',
       log a<=2mu(Y)+1+4log Theta_0(d)+16C_c.                    (5)

   The constant C_c is absolute and independent of the rank-two oracle's factor and running time. In the primary theorem the chain consists of canonical terms and p_W(1)=mu(Y). The present construction only needs that Y is nonzero and saturated and that the bound is tied to this returned Y.
2. Its shape degree D is at most (2d)^C. Given correct abstract rank-two answers, every object computed outside the calls has polynomial height in (2d) times the original input length beta. Sampling calls outside them have ordinary rank at most (2d)^C and at most (2d beta)^C bits.
3. With the Gaussian sampling contract and correct history-dependent rank-two answers, the conditional expected work outside those calls, counting a call as one step, and the conditional expected number of calls, are at most (2d beta)^C.
4. Every rank-two query has at most (2d)^C bits, independently of beta. More precisely, it is an improvement query with a rounded metric as in the preceding chapter, of O(d(d+c_Q)) bits, where c_Q=O(log(2d)) in rank four and at eta=1.

The full source of this contract is primary Theorem 17.16, its bound (17.5), Lemma 16.4 and the operative height and cost proof of Proposition D.4. The degree bound is log D=O(log(2d)+4^2), hence polynomial numerical D. The query-height assertion is the dyadic parameter rounding proved in the improvement chapter. It is not obtained by applying a generic polynomial height estimate to the previous oracle input.

For clarity, the assembly to which this contract refers initializes integral tensor forms by clearing the original metric denominator, computes rank-one forms on determinant powers, and maintains a finite family of shape majorants. Its first stage applies improvement to rectangular shapes and either acquires a certified new canonical term or supplies improved rectangular bounds. Its second stage applies products and the square-root operation to all shapes. The scalar shape-error parameter contracts by 1-1/(4tau), while only rank-four-minus-one new proper terms can be inserted. The combinatorial shape inequalities of primary Lemmas 16.8–16.9 and the two-stage proof of Proposition 17.14 justify this contraction and the particular bound (5). They are part of the assembly dependency; the present chapter does not replace them by a claim that a verifier acquires such forms.

Several stronger outputs of the full Approx theorem are unnecessary here. We do not use its polygon certificate, the completeness of its chain at a specified slope gap, or a subsequent exact Find call. Conversely, replacing mu(Y) in (5) merely by mu_max(V) would be insufficient: the branch test below controls the first returned term, not an unknown earlier canonical term. Independence of (5) from c_Q and from the lower oracle's approximation factor is also indispensable to the uniform choice of C_a.

The remainder of this chapter proves the rank-two construction from this contract. The preceding assembly chapter establishes this contract, so the construction closes the oracle dependency of the improvement chapter by induction on d. The proof below keeps the contract explicit to show the direction of the induction.

## 3. Restriction of scalars with its exact metric

Assume N>=2 and abbreviate E=E_N, E'=E_(N/2), O=O_N and O'=O_(N/2). Put theta=z+z^(-1). Then

    O=O' direct-sum O'theta,       theta^2=2+(z^2+z^(-2)) in O',
    |Nm_(E/Q) theta|=2,       2/theta in O.                       (6)

Indeed O'=Z[z^2+z^(-2)]=Z[theta^2-2], and the sum is direct because E/E' is quadratic. The monic minimal polynomial C_N of theta satisfies C_N(y+y^(-1))=y^N+y^(-N). Evaluating at y=i gives C_N(0)=+/-2. Its constant term proves the norm assertion and, from C_N(theta)=0, the divisibility theta divides 2.

For an O-lattice (M,h) of rank r, its restriction Res M is the same group with O'-action and metric

    h'=(1/2)Tr_(E/E') h.                                         (7)

It has native rank 2r and exactly the same ordinary Euclidean norm, since tr_(N/2) h'=tr_N h. At a real embedding v' of E', with two extensions v_1,v_2,

    (Res M)_(v')=M_(v_1) orthogonal-sum M_(v_2),
    h'_(v')=(1/2)h_(v_1) direct-sum (1/2)h_(v_2).                 (8)

Multiplication by theta acts as (theta_(v_1),-theta_(v_1)) on these summands. It is |theta_(v_1)| times an isometry. Therefore, for every nonzero O'-sublattice Y of Res M,

    mu(theta Y)=mu(Y)-(log 2)/N.                                 (9)

This follows by metric scaling: the mean over v' of log |theta_(v_1)| is (log |Nm theta|)/N.

Comparing the two expressions (1) for the common ordinary lattice yields

    mu(Res M)=mu(M)-(log 2)/(2N).                                (10)

In particular, for native rank two and deg M=0,

    rank_(O') Res M=4,
    deg(Res M)=-2(log 2)/N,       mu(Res M)=-(log 2)/(2N).        (11)

These nonzero corrections come from the trace-basis covolumes. Dropping them would lose the positive-slope line argument and the lower form bound below.

**Lemma 1 (an O'-line extends without losing degree).** If ell'=a'y is a saturated O'-line in Res M and ell=M intersect Ey, then deg ell>=deg ell'.

**Proof.** The module a'Oy lies in ell with finite index, and Nm_(E/Q)(a'O)=Nm_(E'/Q)(a')^2. At every v',

    h'_(v')(y,y)=(h_(v_1)(y,y)+h_(v_2)(y,y))/2
                 >=sqrt(h_(v_1)(y,y)h_(v_2)(y,y)).

Insert these inequalities in the rank-one ideal-and-metric degree formula, and use that passage to a finite-index overmodule only increases degree. This gives the assertion. The ideals need not be principal. □

The restriction is computed by rational field arithmetic, relative trace and a change of module basis. For Pi=O^2 the restricted module is explicitly free on the two copies of {1,theta}. The written size of (Res Pi,h') is polynomial in 2N and the original beta'; no class-group computation is required.

## 4. Extracting an upper-field line from positive lower-field slope

**Lemma 2.** Let M have O-rank two and deg M=0. If Y is a nonzero proper saturated O'-submodule of Res M with mu(Y)>0, one can acquire a saturated O-line ell in M with

    deg ell>=mu(Y).                                               (12)

For rank_(O') Y<=2, take ell=M intersect EY. For rank three, take ell=M intersect (Y_(E') intersect theta Y_(E')). The indicated space is an E-line in each case.

**Proof.** Rank one is Lemma 1. For rank at least two let Y' be the saturation of theta Y in Res M and put Z=Y_(E') intersect theta Y_(E'). Since theta^2 lies in E', the space Z is theta-stable, hence an E-space. Its E'-dimension is even. Equation (9) and saturation give

    deg Y'>=deg Y-(rank Y)(log 2)/N.

If Y+Y' has full rank four, the degree inequality for intersection and sum, followed by (11), gives

    deg(Y intersect Y')>=deg Y+deg Y'-deg(Res M)
                         >=2deg Y-(rank Y-2)(log 2)/N.             (13)

For rank Y=2, if Z were zero, the sum would have full rank and (13) would give 0>=2deg Y, a contradiction. Its even dimension must therefore be two, so Y_(E') is an E-line. Saturation gives Y=Res ell. Equation (10), now for the O-line ell, implies

    deg ell=mu(Y)+(log 2)/(2N)>mu(Y).

For rank Y=3, dimension of Z over E' lies between two and three and is even, hence equals two. Thus Z is an E-line, Y intersect Y'=Res ell, and Y+Y' has rank four. Equations (10) and (13) give

    deg ell=(1/2)deg(Res ell)+(log 2)/(2N)
            >=deg Y=3mu(Y)>=mu(Y).

All the spaces are acquired by exact linear algebra and intersected with the actual M by HNF. This proves both existence and the stated algorithm. □

The lemma needs a positive-slope saturated Y, not a previously known upper-field canonical term. It applies to the first returned term of the Approx chain even when that chain omits some small slope gaps.

## 5. Lifting an integral form to the upper field

Let F' be a symmetric O'-bilinear form on M with values in O'. Define

    F(x,y)=(4/theta^2)[theta^2 F'(x,y)+F'(theta x,theta y)
                   +theta(F'(theta x,y)+F'(x,theta y))].          (14)

The expression in brackets is O-valued and 4/theta^2=(2/theta)^2 belongs to O. Hence F takes values in O on M. It is not merely the relative trace form; it removes the off-diagonal blocks between the two real extensions.

To verify this, at v' write x=x_1+x_2 and y=y_1+y_2 according to (8), with theta_(v_1)=theta_v and theta_(v_2)=-theta_v. At v_1 the bracket equals

    theta_v^2[F'(x,y)+F'(x_1-x_2,y_1-y_2)
                 +F'(x_1-x_2,y)+F'(x,y_1-y_2)]
       =theta_v^2 F'(2x_1,2y_1).

At v_2 the cross terms change sign and the result is theta_v^2 F'(2x_2,2y_2). Thus

    F_(v_i)=16 F'_(v') restricted to M_(v_i).                     (15)

This proves E-bilinearity, symmetry and positivity whenever F' is positive. Since h' restricts to h_(v_i)/2, the comparison

    c_1 h'<=F'<=c_2 h'

lifts exactly to

    8c_1 h<=F<=8c_2 h.                                           (16)

The formula is computed by field arithmetic in E; it introduces no extra extension. Its bit cost is polynomial in the written form and theta. The integrality of 4/theta^2 accounts for the dyadic denominator explicitly.

## 6. The base case over Z

For N=1 compute a Gauss-reduced basis b_1,b_2 for the rational positive metric g, with

    2|g(b_1,b_2)|<=g(b_1,b_1)<=g(b_2,b_2).

If x=g(b_1,b_1)<exp(-2kappa), return the saturated line Zb_1. Its degree is -(1/2)log x>kappa. Otherwise round the symmetric Gram entries of 4exp(2kappa)g in this unimodular basis to nearest integers, and return the resulting integral form h.

For z=z_1b_1+z_2b_2, Gauss reduction gives

    g(z,z)>=x(z_1^2-|z_1z_2|+z_2^2)
            >=(x/2)(z_1^2+z_2^2)
            >=(1/2)exp(-2kappa)(z_1^2+z_2^2).

The rounding changes the quadratic value by at most

    (1/2)(|z_1|+|z_2|)^2<=z_1^2+z_2^2<=2exp(2kappa)g(z,z).

Therefore

    2exp(2kappa)g<=h<=6exp(2kappa)g,                              (17)

which satisfies (3) once C_a>=6. Transforming back from a unimodular basis preserves integrality.

The reduction is polynomial in beta'. Repeatedly subtract a nearest integral multiple of b_1 from b_2, then exchange if the first norm is larger. If an exchange changes x to x' with x/3<x'<x, the next nearest multiple is 0 or +/-1: the old cross term is at most x/2<3x'/2. After that subtraction the second norm is at least x', so no further exchange occurs. Thus every exchange except possibly the last decreases the first norm by a factor at least three. The rational quadratic values have a common denominator of at most exponential size in beta', and the largest current basis norm never increases. There are O(beta') exchanges. The original eigenvalue floor bounds all intermediate basis coordinates by 2^poly(beta'), so exact integer arithmetic has polynomial bit cost. Comparisons with exp(-2kappa) are rational comparisons.

## 7. The recursive algorithm and its output proof

For N>=2 run the oracle-parameterized Approx_(N/2) on (Res Pi,h') with eta=1, using RankTwo_(N/2) for its rank-two calls. Let Y be its first nonzero returned chain term, and let F',a be its form and scale from (5).

If Y is proper and mu(Y)>kappa, return the O-line acquired in Lemma 2. Otherwise return h=F from (14). This is the complete recursion; it invokes no Find call and no canonical oracle over E_N.

The line branch is valid because kappa>=0, so Lemma 2 gives deg ell>=mu(Y)>kappa. In the form branch, either mu(Y)<=kappa or Y=Res Pi. In the latter case (11) gives mu(Y)<0<=kappa. Thus in both cases the first-term scale bound in (5) gives

    a<=exp(2kappa+1+16C_c)Theta_0(N/2)^4.                         (18)

Equations (5) and (16) give

    (3a/5)g<=h<=2ag.                                             (19)

For the lower bound, a positive integral form on a lattice has nonpositive degree in its own metric. Indeed its map to the integral dual is injective with finite-index image, so degree is at most its negative. If F'<=Ch', this implies 2mu(Res Pi)<=log C. Taking C=a/4 and using (11),

    log(a/4)>=-(log 2)/N,
    a>=4*2^(-1/N)>=2.

Hence h>=(6/5)g, stronger than the required lower bound g/3. For the upper bound, Theta_0(N/2)<=Theta_0(N), so choose the single absolute integer

    C_a>=max{6,2exp(1+16C_c)}.                                   (20)

Then (18)-(19) give h<=a_0(N)exp(2kappa)g. All outputs therefore satisfy the required alternatives.

This proof of output correctness uses the Approx assembly output contract for arbitrary supplied lower-field answers, not their termination or approximation quality. Termination is proved separately by induction. It is consequently valid to check the final alternative exactly and reject a malformed external answer; no unproved canonical-filtration decision is required for that check.

The branch comparison mu(Y)>kappa and the final line degree test are exact. For a pseudo-basis W=sum_i b_i f_i over a degree-d real field,

    exp(-2d deg W)=Nm(product_i b_i)^2 Nm(det(h(f_i,f_l))).         (21)

Raise the written exp(2kappa) to the appropriate integer rank and degree to compare slopes. HNF, relative trace, the saturated E-line and form (14) all have polynomial bit cost. The scale bound (18) is used in the proof; the algorithm need not compare transcendental expressions to decide its branch.

## 8. Composition with history-dependent Las Vegas calls

We record the composition principle because a child input and its sampling requests may depend on earlier random outputs.

**Lemma 3.** Let an outer algorithm be sound for every oracle that returns correct history-dependent answers to its subproblems. Suppose, conditionally on the history at entry, its expected work outside subcalls is at most T_0, and its expected number of calls of type i is at most I_i. Suppose each actual subalgorithm is sound, and on every input reached has conditional expected cost at most T_i, uniformly over histories and allowed Gaussian sampling oracles. Then the composition is sound, terminates almost surely, and has conditional expected cost at most

    T_0+sum_i I_i T_i.                                           (22)

**Proof.** Realize fresh random choices and oracle transitions by independent random seeds, with the transition law allowed to depend on the full past. If the internal seeds of the subcalls are held fixed, their terminating answers form a correct history-dependent oracle for the outer algorithm. Nonterminating subcalls can be replaced for this comparison by arbitrary correct answers, which exist by the subproblem hypothesis. The outer Gaussian calls retain their conditional Gaussian contract: their fresh seeds are independent and the expanded preceding history is determined by the fixed subcall seeds and the preceding outer history.

The outer bounds therefore apply after averaging over subcall seeds. For every actual call, its occurrence is measurable before it starts and its conditional cost is at most T_i. Summing these nonnegative costs over all possible calls and taking expectations gives at most I_iT_i, by conditional expectation and monotone convergence. Finite conditional expectations make each reached subcall terminate almost surely; the same bound makes infinitely much outer work have probability zero. Thus the comparison differs from the actual execution only on a null event. Soundness follows from the output contracts. □

The uniform conditional hypotheses are stronger than a bound averaged only over a fixed distribution of inputs. They are supplied by the Gaussian oracle definition, the improvement trial analysis, the Approx assembly cost contract and the induction below. No independence between successive accepted forms or sections is assumed.

## 9. The height-independent recurrence

Let t_N(beta') be the least uniform bound on the conditional expected number of steps of RankTwo_N, counting a sampling call as one step, on inputs of at most beta' bits. It is infinite if no such bound is yet proved. Constants may depend on the fixed sampler output exponent c_s, but not on N or beta'.

For N>=2, restriction gives an Approx input of at most (2N beta')^C bits, native rank four and numerical degree bound D<=(2N)^C. The contract of Section 2 therefore supplies one absolute c>=1, enlarged as needed, with:

* expected outside work and expected number of child calls at most (2N beta')^c;
* outside sampling ranks at most (2N)^c and their written sizes at most (2N beta')^c;
* every RankTwo_(N/2) query of at most (2N)^c bits, independent of beta'.

The last assertion is the substantive height reset at the recursive boundary. At rank four and eta=1, c_Q=O(log(2N)); the improvement query uses fixed r and kappa and rounds t to its fixed dyadic grid. The large original metric, all earlier denominator clearing, and any old majorant denominator are absent from the next rank-two query. Inside Approx, the full Lemma 17.4 reset and the bounded-row attained intersections already proved in the improvement chapter ensure the outside polynomial height bound.

Lemma 3 gives

    t_N(beta')<=(2N beta')^c[1+t_(N/2)((2N)^c)],
    t_1(beta')<=(beta')^c.                                      (23)

This also proves by induction that every t_N is finite. For a transparent solution put L=log_2(2N) and choose an absolute A>=2(c+c^2+1). If the bound

    t_(N/2)(b)<=2^(A(log_2 N)^2)b^c

holds, (23) is at most

    (beta')^c 2^[A(L-1)^2+(c+c^2)L+1]
       <=(beta')^c 2^(A L^2).                                  (24)

The base case is immediate. Thus

    t_N(beta')<=2^{O(log^2(2N))}(beta')^c.                        (25)

The exponent of beta' remains c, rather than being multiplied at every field level. A recurrence with child argument (2N beta')^c would not prove this statement; the rounded-query assertion is necessary.

Sampling calls made below the top level have, by the same contract, ranks at most (2N)^C and sizes at most (2N)^(C+C^2), after enlarging constants. Calls outside the first child recursion have size at most (2N beta')^C. Consequently every sampling instance in the entire algorithm has rank at most (2N)^C and polynomial original bit height, uniformly through the log_2 N field levels. Correct forms and saturated lines have canonical encodings bounded by these inputs; no arbitrary enlarged basis is silently treated as unit cost.

Substituting the previously proved ordinary quantum sampler preserves the form 2^{O(log^2(2N))}poly(beta') for expected running time. Each admitted sampling rank is polynomial in N, its preparation and sampling cost is quasi-polynomial in that rank and polynomial in its written size, and the number of calls is bounded by (25). Charging preprocessing anew whenever necessary is a valid upper bound; reuse is not needed for the estimate. The resulting algorithm is Las Vegas: outputs satisfy exact tests, while expectation uses the conditional Gaussian guarantees.

**Theorem 4 (tower construction from the proved assembly).** Under the rank-four Approx assembly contract of Section 2, the recursion constructs RankTwo_N for every dyadic N. For every sampling oracle, every terminating output satisfies (3) or the strict line-degree alternative. With the Gaussian oracle it terminates almost surely, has the conditional expected bound (25), and uses only sampling instances of rank (2N)^C and polynomial original bit height. Substituting the proved ordinary quantum sampler gives expected quantum time 2^{O(log^2(2N))}poly(beta'), with a fixed original-height exponent.

## 10. Closing general Approx, constants and failures

For general native rank delta>=2 and rational 0<eta<=1, use the full oracle-parameterized Approx assembly proved in the preceding chapter, not only its rank-four specialization. Its degree parameter satisfies

    log D<=C[log(2N)+delta^2+log(1/eta)].

Choose a constant in

    m_*=ceil[(2N/eta)^(C delta^2) 2^(C delta^4)]

large enough to dominate N(2D+1)^(delta^2), all rounded rank-two query sizes, and the polynomial sampling-rank bound in Theorem 4. For original input length beta, the general assembly height theorem then bounds outside sampling instances by rank m_* and size (m_* beta)^C. It bounds expected outside work and the number of RankTwo_N calls by (m_* beta)^C. Each such call has input length at most m_*, independently of beta. Lemma 3 and Theorem 4 therefore give

    expected steps, counting a sampling call as one,
       <=2^{O(log^2(2N))}(m_* beta)^C.                            (26)

Calls within RankTwo_N also have rank at most m_* and polynomial m_*-bit size. This is the operative closure of primary Theorem 14.1 from its oracle-parameterized precursor. Its output assertions remain exactly those supplied by the full assembly contract: a chain of canonical terms containing the gaps greater than 3eta/8, a certificate p_U<=p_W+3eta/16 with exponent at most Cdelta^2 log(2delta N/eta)/eta, and an integral form satisfying

    (3a/(10delta))h<=F<=(a/delta)h,
    log a<=2p_W(1)+4log Theta_0(N)+Cdelta^2.

This paragraph prices the substitution and does not prove the full assembly contract by restating its outputs. With the actual quantum sampler, its cost must additionally be charged at ordinary rank up to m_*; the resulting bound is at most 2^{O(log^2(2m_*))}(m_* beta)^C. No arbitrary-precision sampler request at an unverified width is introduced.

The constants can be selected without a circular dependency. First fix the ordinary Gaussian constant, then the tensor square-root error constants C_z,C_c. Next choose C_a by (20). Choose the improvement constants, including the exponent defining Theta, after C_a; the improvement loss is c_Q=O(log(2N)+delta^2+log log D). Finally choose the shape degree parameter constants C_m,C_M and the arithmetic/time exponents. The mild dependence on log log D permits this order: for D determined by exp(C_M[log(2N)+delta^2+log(1/eta)]), the corresponding improvement loss is dominated by the same parameter bracket after enlarging C_M. The shape output bound (5) contains neither c_Q nor a lower-field oracle constant.

The algorithmic induction is equally explicit:

    Gauss reduction -> RankTwo_1;
    RankTwo_(N/2) + oracle-parameterized Approx_(N/2)
       -> RankTwo_N;
    RankTwo_N + oracle-parameterized Approx_N
       -> the closed Approx_N theorem;
    closed Approx + separate Section 24 finite recovery
       -> Find and exact canonical filtration.

No arrow in this list is reversed. In particular neither Find nor a previously available exact canonical filtration is called to construct RankTwo_N. The preceding two chapters prove the full Approx assembly contract of Section 2, including the shape inequalities and their uniform outside-oracle cost. Together with the restriction, output proof, composition and recurrence here, they complete the second and third arrows. The final Find/Verify arrow remains a separate construction.

All branch decisions and completed outputs use exact arithmetic. Failed sampling or rounding trials already have paid costs in the imported improvement and Approx contracts. With the conditional expectations established, a time cutoff at a prescribed multiple of the bound gives recognized failure with the corresponding Markov bound. Retrying preserves soundness and the stated conditional scope; an unpriced or incorrect external oracle is not assigned a termination guarantee. No first-vector probability, hidden successful branch, or numerical scan of an input bound occurs.

## 11. Source correspondence and audit scope

The primary source is [Quasi-polynomial quantum algorithms for lattices](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/papers/01-quasi-polynomial-quantum-algorithms.pdf), fixed at commit 487d55985d80f85f6b749248c513ec43eae38336. Sections 3–5 develop Lemmas 23.1–23.2. Sections 6–7 develop Construction 23.4 and the complete output proof of Proposition 23.5. Sections 8–9 develop Lemmas 23.3 and 23.6, including all-history composition and the original-height-independent child input. Section 10 records the constant order of Remark 23.7 and the dependency direction of Section 23.4.

The Approx dependency is exactly the relevant part of Theorem 17.16 and (17.5), Lemma 16.4 and Proposition D.4. Its full assembly is proved in the preceding chapter. The already developed [improvement trials and iteration](IMPROVEMENT_TRIALS_AND_CANONICAL_FORM_ITERATION.md) supplies its improvement-query height and conditional trial interfaces. The actual module, integral-form and normalized determinant conventions are those of primary Sections 15 and 17 and the earlier manuscript foundations.

This chapter was prepared by static full source reads and analytical proof checking only. No mathematical program, numerical experiment, test, build or repository edit was performed. A full author receipt records the sources, complete readback, proof checks, running-time recurrence and assembly interface. Complete independent static review preceded publication.
