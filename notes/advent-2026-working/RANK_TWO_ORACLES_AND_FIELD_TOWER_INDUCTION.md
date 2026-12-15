# Rank-two oracles and induction along the real cyclotomic tower

**Alexander Kolpakov — Advent 2026**

A rank-two lattice over the real cyclotomic field of degree \(N\) can be regarded as a rank-four lattice over the subfield of degree \(N/2\). This observation gives a recursion. The [approximation algorithm](TWO_STAGE_APPROXIMATION_AND_CANONICAL_POLYGON.md) needs a subroutine for rank two over the field in which it runs. We use it over the smaller field, where induction has already supplied that subroutine. Its output gives either an integral form over the larger field or a line of provably large degree. This is the restriction-of-scalars construction in §23 of the primary paper. The [shape contraction](SHAPE_ERROR_POTENTIALS_AND_TWO_STAGE_CONTRACTION.md) gives the estimate needed at each step. Exact recovery of the canonical filtration comes later.

## 1. The tower and the rank-two problem

For a power of two \(N\), choose a primitive \(4N\)-th root of unity \(z\) and put
\[
 E_N=\mathbb Q(z+z^{-1}),\qquad
 O_N=\mathbb Z[z+z^{-1}],\qquad [E_N:\mathbb Q]=N .
\]
Write \(\operatorname{tr}_N=N^{-1}\operatorname{Tr}_{E_N/\mathbb Q}\). For the trace pairing \((a,b)\mapsto\operatorname{tr}_N(ab)\), the elements \(1\) and \(z^j+z^{-j}\), \(1\le j<N\), form an orthogonal basis with squared lengths \(1,2,\ldots,2\). For instance, at \(N=2\) and \(z=e^{\pi i/4}\) they are \(1,\sqrt2\); the normalized trace of \(\sqrt2\) vanishes, while that of its square is two. The ordinary squared norm on an \(O_N\)-module with positive field-valued metric \(h\) is \(x\mapsto\operatorname{tr}_N h(x,x)\).

For a module \(M\) of rank \(r\) over \(O_N\), write \(\operatorname{covol}(M)\) for the square root of its ordinary Gram determinant and \(\operatorname{nd}(M)=\operatorname{covol}(M)^{1/(rN)}\). The degree and slope satisfy
\[
 \operatorname{covol}(M)=2^{r(N-1)/2}\exp(-N\deg M),\qquad
 \operatorname{nd}(M)=2^{(1-1/N)/2}\exp(-\mu(M)),\qquad
 \mu(M)=\deg(M)/r. \tag{1}
\]
Multiplying the squared metric by a positive scalar \(a\) decreases each slope by \(\tfrac12\log a\).

The input to the rank-two algorithm is
\[
 \Pi=(O_N^2,g_{r,t}),\qquad
 g_{r,t}(z_1,z_2)=r(z_1-tz_2)^2+z_2^2/r . \tag{2}
\]
Here \(r>0\) is a power of two and \(t\in E_N\). The tolerance \(\kappa\ge0\) is specified by the power of two \(\exp(2\kappa)\). At every embedding the determinant of (2) is one, so \(\deg\Pi=0\). The algorithm must return either a positive integral form \(h\) satisfying
\[
                   \tfrac13g\le h\le a_0(N)e^{2\kappa}g, \tag{3}
\]
or a saturated \(O_N\)-line \(\ell\subseteq\Pi\) with \(\deg_g\ell>\kappa\). Define
\[
 \Theta_0(N)=17N\sqrt{\log(2N^2)},\qquad
 C_a\Theta_0(N)^4\le a_0(N)\le 4C_a\Theta_0(N)^4. \tag{4}
\]
Choose \(a_0(N)\) to be a power of two using a certified upper approximation. Section 7 chooses the absolute integer \(C_a\) independently of both the degree and the lower-field algorithm.

The input records coefficient ideals or ordinary bases for every module involved. Positivity over a totally real field can be checked using its rational trace form. Comparing degrees amounts to comparing rational norms, so equality in a branch test can be decided exactly.

## 2. The rank-four approximation used in the recursion

Let \(d\) be a power of two. We use the version of \(\mathrm{Approx}_d\) in Construction 17.15 of the primary paper, which takes a rank-two oracle as an argument. The preceding chapter proves the following properties at native rank four and tolerance \(\eta=1\).

1. On a given rank-four \(O_d\)-lattice \((V,h')\), every terminating execution, for every sampling oracle and every supplied rank-two oracle, returns a chain of saturated submodules from zero to \(V\), a positive integral form \(F'\), and a positive rational \(a\). If \(Y\) is the first nonzero term returned, then
   \[
       \frac{3a}{40}h'\le F'\le\frac a4h',\qquad
       \log a\le2\mu(Y)+1+4\log\Theta_0(d)+16C_c . \tag{5}
   \]
   The constant \(C_c\) is absolute. In particular it is independent of the rank-two oracle's approximation factor and running time. The full theorem gives canonical terms and \(p_W(1)=\mu(Y)\). The argument here uses that \(Y\) is nonzero and saturated and that (5) refers to this particular term.
2. The degree bound is \(D\le(2d)^C\). For correct rank-two answers, all objects constructed outside the calls have bit length polynomial in \(2d\) times the original input length \(\beta\). Sampling queries outside the calls have ordinary rank at most \((2d)^C\) and at most \((2d\beta)^C\) bits.
3. With the Gaussian sampling guarantee and correct rank-two answers, the expected outside work and the expected number of calls are each at most \((2d\beta)^C\), conditional on the preceding history. Here a call counts as one step.
4. Each rank-two query has at most \((2d)^C\) bits, independently of \(\beta\). Rounding the metric of the improvement query gives the more precise bound \(O(d(d+c_Q))\), where \(c_Q=O(\log(2d))\) at rank four and \(\eta=1\).

These bounds use Theorem 17.16, its inequality (17.5), Lemma 16.4 and Proposition D.4 of the primary paper. For example, \(\log D=O(\log(2d)+4^2)\) gives polynomial numerical degree. Property 4 comes from rounding the parameters of the individual query. A bound polynomial in the previous query's bit length would be too weak for the recursion in Section 9.

The construction first clears the original metric denominator and computes integral forms on determinant powers. Its first stage improves the bounds for rectangular shapes or produces a new canonical term. The second stage uses products and square roots to extend the improved bounds to all shapes. The coefficient of the shape error decreases by the factor \(1-1/(4\tau)\) each round, while a rank-four chain has at most three distinct proper terms. These are the estimates of Lemmas 16.8–16.9 and Proposition 17.14 of the primary paper.

For the tower we use the bound on the term \(Y\) that was actually returned. A bound in terms of the largest slope of \(V\) would leave the branch test in Section 7 undecided. The polygon certificate and the guarantee about missing slope gaps have separate uses in the full approximation theorem.

## 3. Restriction of scalars with its exact metric

Suppose \(N\ge2\). Write \(E=E_N\), \(E'=E_{N/2}\), \(O=O_N\), \(O'=O_{N/2}\), and \(\theta=z+z^{-1}\). Then
\[
 \begin{gathered}
 O=O'\oplus O'\theta,\qquad \theta^2=2+z^2+z^{-2}\in O',\\
 |\operatorname{Nm}_{E/\mathbb Q}(\theta)|=2,\qquad 2/\theta\in O.
 \end{gathered}\tag{6}
\]
Indeed \(O'=\mathbb Z[z^2+z^{-2}]=\mathbb Z[\theta^2-2]\), and \(E/E'\) is quadratic. The monic minimal polynomial \(C_N\) of \(\theta\) satisfies \(C_N(y+y^{-1})=y^N+y^{-N}\). At \(y=i\) it gives \(C_N(0)=\pm2\). Reading the constant term gives the norm, and the identity \(C_N(\theta)=0\) gives \(\theta\mid2\).

For an \(O\)-lattice \((M,h)\) of rank \(r\), the restriction \(\operatorname{Res}M\) is the same additive group with its \(O'\)-action and metric
\[
                       h'=\tfrac12\operatorname{Tr}_{E/E'}h . \tag{7}
\]
It has native rank \(2r\). Its ordinary norm is unchanged because \(\operatorname{tr}_{N/2}h'=\operatorname{tr}_N h\). At a real embedding \(v'\) of \(E'\) with extensions \(v_1,v_2\), the two summands are orthogonal and
\[
 (\operatorname{Res}M)_{v'}=M_{v_1}\oplus M_{v_2},\qquad
 h'_{v'}=\tfrac12h_{v_1}\oplus\tfrac12h_{v_2}. \tag{8}
\]
Multiplication by \(\theta\) acts on the two summands by \(\theta_{v_1}\) and \(-\theta_{v_1}\). Thus it is an isometry multiplied by \(|\theta_{v_1}|\). Averaging \(\log|\theta_{v_1}|\) over \(v'\) gives \(N^{-1}\log|\operatorname{Nm}_{E/\mathbb Q}\theta|\). For every nonzero \(O'\)-sublattice \(Y\) this yields
\[
                       \mu(\theta Y)=\mu(Y)-\frac{\log2}{N}. \tag{9}
\]
Applying (1) over both fields to the same ordinary lattice gives
\[
                     \mu(\operatorname{Res}M)=\mu(M)-\frac{\log2}{2N}. \tag{10}
\]
In particular, if \(M\) has native rank two and degree zero, then
\[
 \operatorname{rank}_{O'}\operatorname{Res}M=4,\qquad
 \deg(\operatorname{Res}M)=-\frac{2\log2}{N},\qquad
 \mu(\operatorname{Res}M)=-\frac{\log2}{2N}. \tag{11}
\]
The correction in (10) comes from the different trace-basis covolumes. Its sign enters both the line-degree estimate and the lower bound on the returned form.

**Lemma 1.** Let \(\ell'=\mathfrak a'y\) be a saturated \(O'\)-line in \(\operatorname{Res}M\), and put \(\ell=M\cap Ey\). Then \(\deg\ell\ge\deg\ell'\).

**Proof.** The lattice \(\mathfrak a'Oy\) has finite index in \(\ell\), and
\(\operatorname{Nm}_{E/\mathbb Q}(\mathfrak a'O)=\operatorname{Nm}_{E'/\mathbb Q}(\mathfrak a')^2\).
At each \(v'\), the arithmetic–geometric mean inequality gives
\[
 h'_{v'}(y,y)=\frac{h_{v_1}(y,y)+h_{v_2}(y,y)}2
            \ge\sqrt{h_{v_1}(y,y)h_{v_2}(y,y)}.
\]
Substitute in the rank-one degree formula. Passing to the finite-index overmodule \(\ell\) can only increase its degree. This argument also applies to nonprincipal coefficient ideals. \(\square\)

Restriction uses relative trace and a basis change over the smaller field. For \(\Pi=O^2\), take a copy of \(\{1,\theta\}\) in each coordinate. The restricted basis and metric have bit length polynomial in \(2N\) and the original length \(\beta'\).

## 4. Extracting an upper-field line from positive lower-field slope

**Lemma 2.** Let \(M\) have \(O\)-rank two and degree zero. From any nonzero proper saturated \(O'\)-submodule \(Y\subset\operatorname{Res}M\) of slope \(\mu(Y)>0\), one can compute a saturated \(O\)-line \(\ell\) satisfying
\[
                                \deg\ell\ge\mu(Y). \tag{12}
\]
If \(\operatorname{rank}_{O'}Y\le2\), take \(\ell=M\cap EY\). For rank three write \(Y_{E'}\) for the \(E'\)-span and take \(\ell=M\cap(Y_{E'}\cap\theta Y_{E'})\).

**Proof.** Lemma 1 handles rank one. At rank two or three let \(Y'\) be the saturation of \(\theta Y\) in \(\operatorname{Res}M\). The space \(Z=Y_{E'}\cap\theta Y_{E'}\) is stable under \(\theta\) since \(\theta^2\in E'\). It is an \(E\)-space, of even dimension over \(E'\). By (9), saturation gives \(\deg Y'\ge\deg Y-(\operatorname{rank}_{O'}Y)(\log2)/N\). If \(Y+Y'\) has full rank, the degree inequality for the intersection and sum, together with (11), gives
\[
 \begin{aligned}
 \deg(Y\cap Y')&\ge\deg Y+\deg Y'-\deg(\operatorname{Res}M)\\
               &\ge2\deg Y-(\operatorname{rank}_{O'}Y-2)\frac{\log2}{N}.
 \end{aligned}\tag{13}
\]

At rank two, \(Z=0\) would give a full-rank sum and \(0\ge2\deg Y\) by (13), contrary to \(\mu(Y)>0\). Thus \(\dim_{E'}Z=2\), and \(Y_{E'}\) is an \(E\)-line. Saturation gives \(Y=\operatorname{Res}\ell\), so (10) yields \(\deg\ell=\mu(Y)+(\log2)/(2N)>\mu(Y)\).

At rank three, the even dimension of \(Z\) is between two and three, so \(Z\) is an \(E\)-line. We have \(Y\cap Y'=\operatorname{Res}\ell\) and \(Y+Y'\) has full rank. Equations (10) and (13) yield
\[
          \deg\ell=\tfrac12\deg(\operatorname{Res}\ell)+\frac{\log2}{2N}
                    \ge\deg Y=3\mu(Y)\ge\mu(Y).
\]
The constructions use exact linear algebra over the two fields and Hermite normal form for the intersections with \(M\). \(\square\)

The hypothesis applies to a positive-slope first term of the returned chain even when that chain omits some small slope gaps.

## 5. Lifting an integral form to the upper field

Given a symmetric \(O'\)-bilinear form \(F'\) on \(M\) with values in \(O'\), define
\[
 \begin{aligned}
 F(x,y)=\frac4{\theta^2}\bigl[&
       \theta^2 F'(x,y)+F'(\theta x,\theta y)\\
            &+\theta\bigl(F'(\theta x,y)+F'(x,\theta y)\bigr)\bigr].
 \end{aligned}\tag{14}
\]
Both the bracket and \(4/\theta^2=(2/\theta)^2\) are integral by (6). To see what this form does at \(v_1\), write \(x=x_1+x_2\), \(y=y_1+y_2\) as in (8), and let \(\theta_v\) be the value of \(\theta\) at \(v_1\). The bracket at \(v_1\) is
\[
 \begin{aligned}
 \theta_v^2\big[&F'(x,y)+F'(x_1-x_2,y_1-y_2)\\
                &+F'(x_1-x_2,y)+F'(x,y_1-y_2)\big]
            =\theta_v^2 F'(2x_1,2y_1).
 \end{aligned}
\]
At \(v_2\) the last two signs reverse, giving \(\theta_v^2F'(2x_2,2y_2)\). Consequently
\[
                         F_{v_i}=16\,F'_{v'}\big|_{M_{v_i}} . \tag{15}
\]
This proves \(E\)-bilinearity and symmetry, and positivity whenever \(F'\) is positive. Since \(h'|_{M_{v_i}}=h_{v_i}/2\), the inequalities \(c_1 h'\le F'\le c_2 h'\) give
\[
                              8c_1h\le F\le8c_2h. \tag{16}
\]
Formula (14) uses only arithmetic in \(E\) and has polynomial bit cost in the given form and \(\theta\).

## 6. The base case over the integers

For \(N=1\), compute a Gauss-reduced basis \(b_1,b_2\) of the positive rational metric \(g\), so
\[
               2|g(b_1,b_2)|\le g(b_1,b_1)\le g(b_2,b_2).
\]
Set \(x=g(b_1,b_1)\). If \(x<e^{-2\kappa}\), return the saturated line \(\mathbb Z b_1\) of degree \(-\tfrac12\log x>\kappa\). Otherwise round the symmetric Gram entries of \(4e^{2\kappa}g\) in this unimodular basis to nearest integers, obtaining a form \(h\). For \(z=z_1b_1+z_2b_2\), reduction gives
\[
 g(z,z)\ge x(z_1^2-|z_1z_2|+z_2^2)
        \ge\tfrac{x}{2}(z_1^2+z_2^2)
        \ge\tfrac12 e^{-2\kappa}(z_1^2+z_2^2).
\]
Rounding changes the quadratic value by at most
\(\tfrac12(|z_1|+|z_2|)^2\le z_1^2+z_2^2\le2e^{2\kappa}g(z,z)\).
Therefore
\[
                           2e^{2\kappa}g\le h\le6e^{2\kappa}g, \tag{17}
\]
which satisfies (3) for \(C_a\ge6\). Returning to the original unimodular basis preserves integrality.

For the running time, repeatedly subtract a nearest integral multiple of \(b_1\) from \(b_2\), and exchange the vectors if the first now has larger norm. Suppose an exchange changes \(x\) to \(x'\) with \(x/3<x'<x\). The old cross term has magnitude at most \(x/2<3x'/2\), so the next nearest multiple is \(0\) or \(\pm1\). After this subtraction the second squared norm is at least \(x'\), and the exchanges stop. Every exchange except possibly the last therefore reduces the first squared norm by a factor of at least three. The quadratic values have a common denominator of at most exponential size in \(\beta'\), and the largest basis norm never increases. This gives \(O(\beta')\) exchanges. The smallest eigenvalue of the original Gram bounds the intermediate coordinates by \(2^{\operatorname{poly}(\beta')}\). The entire computation, including the rational comparisons with \(e^{-2\kappa}\), has polynomial bit cost.

## 7. The recursive algorithm and its output proof

For \(N\ge2\), apply the approximation algorithm over \(E_{N/2}\) to \((\operatorname{Res}\Pi,h')\) with \(\eta=1\). Induction supplies its rank-two calls. Write \(Y\) for the first nonzero term of the returned chain, and take \(F'\) and \(a\) from (5).

If \(Y\) is proper and \(\mu(Y)>\kappa\), Lemma 2 supplies the required \(O_N\)-line: its degree is at least \(\mu(Y)>\kappa\ge0\). In every other case return the form \(h=F\) from (14). To verify this choice, first observe that \(\mu(Y)\le\kappa\). This holds by the test if \(Y\) is proper and by (11) if \(Y=\operatorname{Res}\Pi\), since then \(\mu(Y)<0\). Equation (5) gives
\[
             a\le e^{2\kappa+1+16C_c}\Theta_0(N/2)^4. \tag{18}
\]
Combining (5) and (16) gives the two inequalities
\[
                 (3a/5)g\le h\le 2ag . \tag{19}
\]
For the lower bound on \(a\), a positive integral form gives an injection of a lattice into its integral dual. The finite index of its image implies that the degree of the lattice is at most the degree of the dual, its negative. Applied to \(F'\le Ch'\), this gives \(2\mu(\operatorname{Res}\Pi)\le\log C\). Taking \(C=a/4\) and using (11), we deduce
\[
              \log(a/4)\ge-(\log 2)/N,\qquad a\ge4\cdot2^{-1/N}\ge2.
\]
Consequently \(h\ge(6/5)g\). For the upper bound use \(\Theta_0(N/2)\le\Theta_0(N)\) and choose once and for all an integer
\[
                  C_a\ge\max\{6,2\exp(1+16C_c)\}. \tag{20}
\]
Equations (18) and (19) now give \(h\le a_0(N)e^{2\kappa}g\), as required in (3).

This proves correctness whenever the lower-field calls return correct answers. Section 8 accounts for their random running times. The branch and the final line test use exact arithmetic. For a pseudobasis \(W=\sum_i\mathfrak b_i f_i\) over a real field of degree \(d\), we have
\[
 e^{-2d\deg W}
    =\operatorname{Nm}\Bigl(\prod_i\mathfrak b_i\Bigr)^2\,
       \operatorname{Nm}\bigl(\det(h(f_i,f_j))_{ij}\bigr). \tag{21}
\]
Thus a slope test compares a rational norm product with an integer power of the given \(e^{2\kappa}\). Hermite normal form, relative traces, intersection with the saturated line, and the construction of (14) all have polynomial bit cost. Equation (18) bounds the returned form without requiring a numerical logarithm at a decision boundary.

## 8. Composition with history-dependent Las Vegas calls

A recursive subproblem and its sampling queries can depend on earlier random outputs. The following estimate accounts for this dependence.

**Lemma 3.** Suppose an outer algorithm is sound for every oracle giving correct history-dependent answers. Conditional on the history at entry, let \(T_0\) bound its expected work outside subcalls and \(I_i\) bound its expected number of calls of type \(i\). Suppose every subalgorithm is sound and its conditional expected cost on each reached input is at most \(T_i\), uniformly over histories and allowed Gaussian sampling oracles. Then the composition is sound, terminates almost surely, and has conditional expected cost at most
\[
                              T_0+\sum_i I_i T_i. \tag{22}
\]

**Proof.** Give each transition fresh random bits, allowing its law to depend on the full past. Fixing the subcalls' random bits defines a history-dependent oracle for the outer algorithm. To define this comparison oracle everywhere, assign any correct answer on a subcall history that would fail to terminate. The outer sampling transitions still use independent fresh bits, and their conditional laws satisfy the Gaussian sampling guarantee. Thus the outer cost and call-count bounds apply after averaging over the subcalls' random bits.

Whether a given call occurs is known before it starts. Conditional on its occurrence and that history, its expected cost is at most \(T_i\). Sum over all possible calls of type \(i\). Monotone convergence applies to these nonnegative costs and gives the bound \(I_iT_i\), hence (22). Each reached subcall terminates almost surely by its finite conditional expected cost, and the bound on outer work also excludes an infinite computation except on a null event. The comparison thus gives the same output law as the actual computation, whose answers are sound. \(\square\)

The Gaussian sampling definition, the improvement trials, the approximation procedure, and the induction in Section 9 give these uniform conditional estimates. Successive returned forms and submodules may be dependent.

## 9. The height-independent recurrence

Let \(t_N(\beta')\) be the least uniform bound on the conditional expected number of steps of \(\mathrm{RankTwo}_N\) on inputs of at most \(\beta'\) bits, counting a sampling call as one step. Allow the bound to be infinite until proved finite. The constants may depend on the fixed sampler output exponent \(c_s\).

For \(N\ge2\), restriction produces a rank-four approximation input of at most \((2N\beta')^C\) bits with \(D\le(2N)^C\). Section 2 gives an absolute \(c\ge1\) with the following properties.

- Expected outside work and expected number of child calls are each at most \((2N\beta')^c\).
- Outside sampling queries have rank at most \((2N)^c\) and size at most \((2N\beta')^c\).
- Each \(\mathrm{RankTwo}_{N/2}\) query has at most \((2N)^c\) bits.

In the last bound the input size \(\beta'\) has dropped out. At rank four and \(\eta=1\), \(c_Q=O(\log(2N))\). The improvement query uses fixed \(r,\kappa\) and rounds \(t\) on a fixed dyadic grid. Consequently the original metric denominator and the denominators of earlier bounds do not enter the child's input. Within the outer approximation procedure, the height reset of Lemma 17.4 and the bounded-row lattice intersections of the improvement chapter give the stated outside bound.

By Lemma 3 and the base case,
\[
 t_N(\beta')\le(2N\beta')^c\bigl[1+t_{N/2}((2N)^c)\bigr],\qquad
 t_1(\beta')\le(\beta')^c . \tag{23}
\]
In particular every \(t_N\) is finite. Set \(L=\log_2(2N)\) and take \(A\ge2(c+c^2+1)\). If \(t_{N/2}(b)\le2^{A(\log_2 N)^2}b^c\), substitution in (23) yields
\[
 t_N(\beta')\le(\beta')^c\,2^{A(L-1)^2+(c+c^2)L+1}
                         \le(\beta')^c\,2^{AL^2}. \tag{24}
\]
The initial bound in (23) starts the induction. Hence
\[
                         t_N(\beta')\le2^{O(\log^2(2N))}(\beta')^c. \tag{25}
\]
Rounding at the recursive call keeps the exponent of \(\beta'\) equal to \(c\) at every level.

After enlarging absolute constants, sampling queries below the top level have rank at most \((2N)^C\) and size at most \((2N)^{C+C^2}\). Queries outside the first child recursion have at most \((2N\beta')^C\) bits. Through all \(\log_2 N\) levels, each sampling instance thus has polynomial original bit length and rank at most \((2N)^C\). The returned forms and saturated lines can be represented in canonical encodings bounded by these input sizes.

**Theorem 4 (tower construction).** Under the rank-four approximation assumptions of Section 2, the recursion constructs \(\mathrm{RankTwo}_N\) for every dyadic \(N\). For every sampling oracle, each terminating output satisfies (3) or the strict line-degree alternative. With a Gaussian oracle the computation terminates almost surely, has conditional expected cost (25), and uses the sampling ranks and bit sizes just established. Substituting the ordinary quantum sampler gives expected running time \(2^{O(\log^2(2N))}\operatorname{poly}(\beta')\), with a fixed exponent on original input size.

Indeed both the preparation and sampling costs are quasipolynomial in the sampling rank and polynomial in the written input size. Charging preparation anew at every call and summing over the expected number of calls bounded by (25) gives the claimed quantum time. Correct outputs are checked exactly.

## 10. General rank, choice of constants, and failure

For native rank \(\delta\ge2\) and rational \(0<\eta\le1\), apply the full approximation algorithm of the preceding chapter with the rank-two subroutine now available. Its degree parameter satisfies
\[
                     \log D\le C[\log(2N)+\delta^2+\log(1/\eta)] .
\]
Choose \(C\) in
\[
                   m_*=\left\lceil(2N/\eta)^{C\delta^2}
                                      2^{C\delta^4}\right\rceil
\]
large enough that \(m_*\) bounds \(N(2D+1)^{\delta^2}\), all rounded rank-two query sizes, and the polynomial sampling-rank bound in Theorem 4. For original input length \(\beta\), the outside sampling queries have rank at most \(m_*\) and size at most \((m_*\beta)^C\). Both expected outside work and expected number of \(\mathrm{RankTwo}_N\) calls are at most \((m_*\beta)^C\). Each child input has at most \(m_*\) bits independently of \(\beta\). Therefore Lemma 3 and Theorem 4 give
\[
 \mathbb E[\text{steps, counting each sampling call as one}]
              \le2^{O(\log^2(2N))}(m_*\beta)^C . \tag{26}
\]
Sampling calls inside \(\mathrm{RankTwo}_N\) also have rank at most \(m_*\) and size polynomial in \(m_*\). With the quantum sampler their cost gives an overall bound \(2^{O(\log^2(2m_*))}(m_*\beta)^C\).

This substitution proves the running-time assertion in Theorem 14.1 of the primary paper. The approximation algorithm returns a chain of canonical terms containing the slope gaps greater than \(3\eta/8\). It also returns a certificate \(p_U\le p_W+3\eta/16\) with exponent at most \(C\delta^2\log(2\delta N/\eta)/\eta\) and an integral form satisfying
\[
 \frac{3a}{10\delta}h\le F\le\frac a\delta h,\qquad
 \log a\le2p_W(1)+4\log\Theta_0(N)+C\delta^2.
\]

Choose constants in the following order. First fix the ordinary Gaussian constant and the tensor square-root error constants \(C_z,C_c\). Choose \(C_a\) by (20), then the improvement constants, including the exponent defining \(\Theta\). Its loss is \(c_Q=O(\log(2N)+\delta^2+\log\log D)\). Finally choose the constants \(C_m,C_M\) for the shape degree and the arithmetic and time exponents. When \(D\) is chosen on the scale \(\exp(C_M[\log(2N)+\delta^2+\log(1/\eta)])\), the \(\log\log D\) term permits the same expression in brackets to bound the loss after enlarging \(C_M\), as proved in the shape chapter. Inequality (5) is independent of \(c_Q\) and of the lower-field oracle's constant.

The construction begins with Gauss reduction for \(\mathrm{RankTwo}_1\). At each larger degree, \(\mathrm{RankTwo}_{N/2}\) supplies the oracle for \(\mathrm{Approx}_{N/2}\), and the result constructs \(\mathrm{RankTwo}_N\). Inserting this last subroutine in \(\mathrm{Approx}_N\) proves the approximation theorem at degree \(N\). Exact recovery and verification of the canonical filtration then use the separate finite recovery construction in Section 24 of the primary paper.

All branch decisions and completed outputs use exact arithmetic. The improvement and approximation bounds include the work of failed trials. Cutting off a run at a prescribed multiple of its conditional expected time gives a recognizable failure with the probability bound from Markov's inequality. Repetition preserves soundness under the same conditional hypotheses.

## 11. Source correspondence and audit scope

The primary source is [Quasi-polynomial quantum algorithms for lattices](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/papers/01-quasi-polynomial-quantum-algorithms.pdf), fixed at commit 487d55985d80f85f6b749248c513ec43eae38336. Sections 3–5 develop Lemmas 23.1–23.2. Sections 6–7 develop Construction 23.4 and the complete output proof of Proposition 23.5. Sections 8–9 develop Lemmas 23.3 and 23.6, including all-history composition and the original-height-independent child input. Section 10 records the constant order of Remark 23.7 and the dependency direction of Section 23.4.

The Approx dependency is exactly the relevant part of Theorem 17.16 and (17.5), Lemma 16.4 and Proposition D.4. Its full assembly is proved in the preceding chapter. The already developed [improvement trials and iteration](IMPROVEMENT_TRIALS_AND_CANONICAL_FORM_ITERATION.md) supplies its improvement-query height and conditional trial interfaces. The actual module, integral-form and normalized determinant conventions are those of primary Sections 15 and 17 and the earlier manuscript foundations.
