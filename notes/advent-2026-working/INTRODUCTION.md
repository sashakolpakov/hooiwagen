# Integral metrics, tensor tags, and exact lattice readout

**Alexander Kolpakov — Advent 2026**

[Current results, remaining exact-search gap, and practical resource limits](RESULTS_AND_REMAINING_GAP.md) gives a short guide to the theorem statements below.

The [Euclidean prime-kernel reduction](RESULTS_AND_REMAINING_GAP.md#a-universal-approximation-family-and-its-exact-search-requirement) transfers every target minimum to an original shortest word. Chapter 47 gives exact homogeneous search at a computable, input-dependent cost. A uniform quasipolynomial bound for that search remains open.

## Abstract

We develop quantum algorithms for two exact structural tasks: finding unit vectors and unimodular orthogonal summands in an ordinary integral lattice, and computing the canonical filtration of a lattice with an isometric action of a power-of-two cyclotomic ring. The filtration organizes the lattice into successive pieces ordered by normalized determinant. The exposition includes the required short-vector advice, finite Gaussian and Fourier states, exact verification, failure probabilities, and dependence on the original binary input. It also derives Gaussian preparation at arbitrary rational centers and independent short vectors from the proved canonical-filtration algorithm.

For every fixed cyclotomic module rank and every fixed constant, we list the complete affine ball whose squared radius is at most that constant times the least squared canonical slope. The target and rational invariant metric are arbitrary, and all boundary ties are retained. A nonzero word in the complete homogeneous ball gives exact shortest-word recovery; a nonempty complete affine ball gives exact closest-word recovery. Canonical quotient lists, Gaussian lifts and height reduction also give an unconditional sublinear length-approximation factor in the field degree, for every rational target and all ordinary successive minima. The running time is quasipolynomial in the field degree and polynomial in the original binary input, with the exact clocks stated below.

Polynomial maps connect these structural algorithms to the original shortest-vector problem. We construct their actual integer value lattices, search finite families of integral metrics, and give complete recovery algorithms from accepted polynomial values or equations back to original lattice words. A metric family that protects one original minimum yields exact recovery. Simultaneous equations and their complete finite root lists can be processed coherently, with every candidate checked in the original metric.

For marked inputs of fixed module rank, compact free frames preserve every original minimum and its grade. Fourier samples give scalar or joint tag sections with explicit probability and determinant bounds, and several sampling steps admit classical algorithms. Chapter 47 gives a circuit that tests the span of tensor tags at a specified original grade and reads a word on acceptance. It also constructs a centered source containing every shortest word. Restricting its quotient by Voronoi tests preserves a shortest word among the surviving classes or the saved candidates. Another search fits subspaces to original grade and score data, then solves integer sections at their measured dimensions. These costs include setup and readout. End-to-end performance remains unmeasured.

## Unconditional results and the separate coverage premise

**Theorem A (the primary ordinary integral unit/summand algorithm).** The algorithm of the [primary manuscript](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/papers/01-quasi-polynomial-quantum-algorithms.pdf), whose proof is developed in full in the following chapters, has this unconditional guarantee. Given a positive-definite integral Gram matrix of rank \(P\) and rational \(0<\epsilon\le 1/2\), it always returns valid pairwise orthogonal unimodular summands, and with probability at least \(1-\epsilon\) returns all indecomposable unimodular summands. Selecting the rank-one summands gives a sound list of unit vectors; on the same completeness event this is the complete list, of size at most \(2P\). Short dual advice is acquired from the original Gram by a Las Vegas procedure, not supplied by an oracle. The expected total cost is

\[
\max(2,P)^{O(\log(2P)+\log\log(4P))}\operatorname{poly}(\beta,\log(1/\epsilon)),
\]

where \(\beta\) is the original written input size and the polynomial exponent is absolute. The [Fourier/bootstrap chapter, Section 7](DUAL_GAUSSIAN_BOOTSTRAP.md#7-what-the-complete-pipeline-now-establishes) gives the explicit sum of the two copy budgets and closes the proof. Every returned summand and unit is valid even on an incomplete run; failure of completeness is not a certificate of absence.

**Theorem B (conditional original shortest-word recovery).** The theorem in Section 1 applies Theorem A to an acquired finite bank of ordinary integral metrics on an actual tag lattice. It recovers an original shortest word if one of the written source-derived or supplied cones protects one original minimum. The original lattice may have any written positive rational Gram; its tag, portfolio, generated metrics and all heights must satisfy the charged input assumptions below. No cyclotomic mark or marked preprocessing is needed in this rational-tag composition.

The quantum part of this composition is the repeated ordinary unit/summand extraction subroutine, including its advice bootstrap and probability amplification. It is not one quantum gate or one call. Exact tag acquisition, the elementary two-form bank, projective inversion and original-energy comparison are classical. Separately stated marked preprocessing in other research notes is not silently imported here.

**Theorem C (complete affine balls at every fixed least-slope multiple).** Let \(R=\mathbb Z[\zeta_{2n}]\), where \(n\) is a power of two. Fix the native module rank \(r\) and a constant \(C\ge1\). Let \(P\) be a projective marked \(R\)-lattice with an arbitrary positive rational invariant Gram matrix, and let \(s_1(P)\) be its least canonical squared determinant slope. Given a rational center \(z\) and a rational cap \(B\le C s_1(P)\), a bounded-error quantum algorithm lists every \(x\in P\) with \(q(x-z)\le B\), including all ties, in

\[
             2^{O_{r,C}(\log^2(2n))}\operatorname{poly}_r(\beta)
\]

time at fixed success probability. Here \(\beta\) is the original written input length; Section 19I's height reduction makes its polynomial exponent independent of \(C\). At fixed \(r,C\), a second implementation certifies the complete closed list, including an empty list, in zero-error expected time \(2^{O_{r,C}(\log^2(2n))}\beta^{O_{r,C}(1)}\). It verifies the filtration answers and replays every deterministic branch. A recognized failure triggers a retry. A nonzero word in the complete homogeneous ball gives exact SVP by minimizer selection; a nonempty complete affine ball gives exact CVP. The theorem does not assert that either ball is nonempty. The proof, including all false branches and nonfree modules, is [Chapter 47, Section 19H](FINITE_CAP_ARITHMETIC_CERTIFICATES_AND_ORIGINAL_WORD_RECOVERY.md#19h-complete-affine-balls-in-every-fixed-native-rank).

**Theorem D (uniform sublinear approximation at fixed module rank).** Put \(L=\lceil\log_2(2n)\rceil\). For every efficiently computable integer schedule \(1\le w(n)\le L\) tending to infinity, one algorithm on every such fixed-rank marked input achieves a length-approximation factor \(o_r(n)\) for CVP at every rational target and simultaneously for all ordinary successive minima, with clock

\[
             2^{O_r(L^2w(n))}\operatorname{poly}_r(\beta).
\]

The successive-minimum output is an ordinary independent frame: its \(k\)-th vector has length at most the claimed factor times \(\lambda_k(P)\). CVP at distance zero is recovered exactly. These guarantees hold with the declared bounded error. The same height-reduction wrapper reports completed normalized exact-ball cutoffs, measured in multiples of \(s_1(P)\), whose worst-case lower bound diverges uniformly over original input heights; it gives no numerical growth rate for that multiplier and does not identify it with \(w(n)\). Timed-out trials supply no empty-ball certificate. [Chapter 47, Section 19I](FINITE_CAP_ARITHMETIC_CERTIFICATES_AND_ORIGINAL_WORD_RECOVERY.md#19i-uniform-approximation-through-canonical-quotients-and-height-reduction) proves these statements and the stronger explicit unary approximation obtained from Section 19E. Neither the approximation guarantee nor a widening bounded-radius window proves unrestricted exact SVP.

**Theorem E (logarithmic affine balls from a dense integral embedding).** Fix the native rank \(r\) and positive constants \(C,b\). Write \(d=rn\) and \(g=(\det G)^{1/d}\). Suppose there exist a full-column-rank integer matrix \(A\) and \(a>0\) with \(aA^tA\preceq G\) and \(g\le Ca\). The matrix may have more than \(d\) rows and need not respect the mark. Without being given \(A\) or \(a\), a bounded-error quantum algorithm lists the entire original affine ball at any rational center through squared cap \(B\le b g\lceil\log_2(2n)\rceil\), including ties, in \(2^{O_{r,C,b}(\log^2(2n))}\operatorname{poly}_r(\beta)\) time. [Chapter 47, Section 19M](FINITE_CAP_ARITHMETIC_CERTIFICATES_AND_ORIGINAL_WORD_RECOVERY.md#19m-logarithmic-radius-lists-from-hidden-integral-embeddings) proves the dual-list acquisition and exact original readout. It also gives a rational matrix certificate that remains sound on a partial acquired list. The embedding condition is a substantive restriction; the universal cubic-section representation does not establish its fixed determinant ratio.

[Sections 19K–19L](FINITE_CAP_ARITHMETIC_CERTIFICATES_AND_ORIGINAL_WORD_RECOVERY.md#19k-connected-supports-acquired-banks-and-an-original-grade-cutoff) give additional exact algorithms with checked input-dependent budgets. Connected-support groups determine a largest affordable original grade; one final search returns the minimum and all ties if they occur by that cutoff, or certifies the nonzero ball empty through it. Physical split indices, compatible histograms and integral difference maps retain their actual lower-dimensional solve costs. A six-state Smith-width certificate replaces a specified \(2^{50}\)-state residue recurrence on the reviewed example. These are analytical guarantees, not practical benchmarks or a universal first-covering budget.

On an integral marked parent, [Section 19N](FINITE_CAP_ARITHMETIC_CERTIFICATES_AND_ORIGINAL_WORD_RECOVERY.md#19n-ordinary-readings-and-the-cost-of-their-integral-fibers) retains complete fixed-numerical-radius lists and approximation after ordinary linear constraints destroy the mark on a fiber. Its clock charges the actual incoming index and Gram determinant numerically. Exact integral quotient costs can also reduce a large original cap to an affordable residual. On a high-minimum unimodular source, one computed ordinary plane handles every successful score of a supplied short row; the theorem does not supply a row that succeeds on every input.

[Chapter 43](ORIGINAL_CARRY_CHAMBERS_AND_COMPATIBLE_POLYNOMIAL_METRICS.md) develops a cap-sensitive route: input-built singleton chambers at fixed native rank, compatible polynomial metrics, and complete recovery from a measured canonical prefix. Its scalar-packing extension also constructs the coefficient module and root terminal for arbitrary ordinary rational lattices. The original energy and all quantum/classical costs remain explicit; geometric isolation alone does not establish the required nonzero prefix, and the energy cap is supplied.

[Chapter 44](ELLIPSE_METRICS_AND_EXACT_ENERGY_SEARCH.md) gives a sufficient ellipse determinant test for that cap route and an exact search over original energy grades. Its compatible field metric combines independently acquired local orientations without an exponential choice bank. Passing branches have complete original-word recovery; the argument does not assert that every input has a passing first-bearing branch.

[Chapter 45](ACQUIRING_RECTANGLE_METRICS_AND_RECOVERING_ORIGINAL_WORDS.md) acquires the best rectangle coefficient metric up to a specified ordinary-determinant margin, with an elementary degree-two specialization and exact original-energy search. The separate [projection certificate](../research-audits/global-unconditional-audit-2026-12-06/CERTIFIED_SMALL_PROJECTIONS_AND_OPTIMAL_ORIGINAL_CAP_METRICS.md) permits the same measured optimization on an exact small projected cap when its minimum-energy lift meets every omitted inequality. These metric suppliers retain the original objective and complete passing-branch readout; a first-bearing passing domain is still required.

[Chapter 46](CONVEX_ORIGINAL_CAPS_AND_ACQUIRED_EQUATIONS.md) replaces the enclosing rectangle by the actual projection of a convex original cap, retaining arbitrarily many written linear inequalities. Actual support points, conditioned outer polygons and a uniform polynomial bound yield a compatible metric within a prescribed relative ordinary-determinant margin. Robust original-energy search tolerates nonmonotone approximate certificates. Complete original-word recovery still requires a first-bearing cap with the stated optimum margin; the chapter does not establish that margin for every input.

## 1. Original words, actual values, and the coverage premise

Let \(L\) have an actual basis \(b_1,\ldots,b_N\) and positive rational Gram \(G\). Its words are \(x=\sum_i z_i b_i\) for \(z\in\mathbb Z^N\), and \(q(x)=z^{t}Gz\). Exact SVP minimizes this ORIGINAL \(q\) over nonzero words. Taking the integer span of polynomial tags never changes the original word set: general elements of that span need not be individual tags.

Use one of the following rational-coordinate tags.

* Full degree \(h\ge 1\): \(\Phi(z)=(z^\alpha)_{\lvert\alpha\rvert=h}\), \(P=\binom{N+h-1}{h}\), and \(\Lambda=\operatorname{span}_{\mathbb Z}\{\Phi(z):z\in\mathbb Z^N\}\subset\mathbb Z^P\).
* Compressed odd degree \(h\ge 1\): \(\Phi(z)=(z_1^h,\ldots,z_N^h)\), \(P=N\), and \(\Lambda=\mathbb Z^N\) exactly.

The actual \(\Lambda\) is acquired, not replaced by a saturation. Both maps are nonzero on every nonzero word. Every primitive word has a primitive tag in \(\Lambda\). A supplied rational line can be tested for a nonzero tag and, if it passes, decoded to one primitive original integer direction. The full tag permits both degree parities and all mixed monomials. The compressed tag retains \(P=N\) while allowing a much larger numerical degree.

A form \(Q\) on \(\Lambda\) is integral when its entire bilinear Gram in an actual basis of \(\Lambda\) has integer entries. Its positivity is positive definiteness on the full rational feature space.

**Coverage premise.** A fully charged source-derived or supplied portfolio consists of pairs of rational positive-semidefinite forms \((A_j,B_j)\) on \(\Lambda\), with \(A_j+B_j\) positive definite. For one pair, positive rational weights \(u,v\) give a form \(Q=uA_j+vB_j\) that is integral on \(\Lambda\) and satisfies \(Q(\Phi(z_*),\Phi(z_*))=1\) for at least one original shortest nonzero word \(z_*\).

Neither that word nor the successful weights are supplied. The premise is a property of the portfolio, not a promise that an unsuccessful quantum run can test. Section 3 proves that the premise is unchanged if one instead permits totally positive weights in a dyadic real field, requires integrality on the actual scalar extension, and asks for a local product below two. This equivalence applies to the stated homogeneous rational family. It does not apply automatically to affine parameter slices, nonrational matrix dictionaries, or arbitrary cap-dependent value modules.

**Theorem B (exact recovery under cone coverage).** Given the original lattice, either tag, the written portfolio and rational \(0<\epsilon\le 1/2\), a quantum-classical algorithm returns verified original lattice words or reports failure. Under the coverage premise, it returns an original shortest word with probability at least \(1-\epsilon\). It requires no determinant gap, proper tensor section, first-shell list, successful-weight oracle or evaluation of the unknown target.

Tag arithmetic and original readers are classical. Each cone supplies a finite integral metric bank of polynomial written-bit size. Every bank metric is processed as an ordinary integral lattice in dimension \(P\). On the completeness event all its unit vectors are listed; there are at most \(2P\). The full bank, every rejected unit vector and the original-coordinate tests are paid.

Writing \(T(P,\beta)=P^{4\log_2 P+4\log_2\log_2(4P)}\beta^C\) for the primary bound, the cost is the sum of the ordinary \(T\)-costs, including expected short-dual advice and completeness amplification, plus polynomial numerical acquisition/readout work. All generated metric heights and error parameters enter \(\beta\). Full degree \(h=\log^{O(1)}(2N)\) has general quasipolynomial coordinate and node counts. The compressed odd tag has quantum dimension \(N\) independently of \(h\) and permits general quasipolynomial numerical \(h\), charging power heights and all reader work. A fully charged quasipolynomial portfolio preserves general quasipolynomial dimension dependence and a fixed polynomial exponent on original written height. These are asymptotic bounds, not claims of practical quantum efficiency.

## 2. Exact tag arithmetic and original-line readers

For the full tag, evaluate at the \(Q=\binom{N+h}{h}\) integer simplex nodes \(a\ge 0\), \(\sum a_i\le h\). The vector Newton identity is

\[
\Phi(z)=\sum_{\lvert a\rvert\le h}\binom{z}{a}\Delta^a\Phi(0).
\]

Every difference is an integer combination of these actual node values. Every \(\binom{z}{a}\) is integral, also for negative coordinates. Thus the node lattice equals \(\Lambda\). Its rational rank is \(P\): a homogeneous polynomial zero at all nodes has all its Newton coefficients zero. Column HNF acquires an actual basis without saturation. Node entries have \(O(1+h\log(h+1))\) bits; HNF, inverses and transport have polynomial cost in \(N,h,P,Q\) and the charged heights. For the compressed tag, \(\Phi(e_i)=e_i\) gives \(\Lambda=\mathbb Z^N\) directly.

A shortest original word is primitive. If \(z\) is primitive, choose integers \(a_i\) with \(\sum a_i z_i=1\). The monomial coefficients of \((\sum a_i X_i)^h\) define an integer linear functional on \(\Lambda\) taking \(\Phi(z)\) to one. Thus \(\Lambda\cap\mathbb Q\Phi(z)=\mathbb Z\Phi(z)\). For compressed powers use \(\gcd(z_1^h,\ldots,z_N^h)=1\). These Bezout functionals prove primitivity; the acquisition algorithm does not require the unknown word or its functional.

For a full-tag line represented by \(w\), find a nonzero pure-power coordinate \(w_{h e_i}\), put \(r_j=w_{(h-1)e_i+e_j}/w_{h e_i}\), and test every identity

\[
w_\alpha=w_{h e_i}\prod_j r_j^{\alpha_j}.
\]

If they hold, clearing denominators and the integer coordinate gcd gives a primitive direction \(z_0\). These tests are necessary and sufficient for a nonzero tag on the line, and the original integer fiber is exactly \(\mathbb Z z_0\). They work for even \(h\) and for \(h=1\). For compressed odd powers require each rational ratio \(w_j/w_i\) to be a perfect \(h\)-th power in \(\mathbb Q\), and take its unique signed rational root. Oddness removes independent sign choices. Clear denominators and gcd in the same way. No \(h^N\) root enumeration is needed.

Vectors returned in an acquired arithmetic basis are first transported to the raw tag coordinates. Every accepted primitive direction is lifted through the original actual basis and evaluated in \(G\). Its two signs minimize original \(q\) along that direction. The finite tests include all coordinates and their actual heights; no transformed tensor norm chooses the final original word.

## 3. Field-product certificates descend to ordinary unit metrics

This section proves why the artificial number-field dimension is unnecessary for the rational-family algorithm. Fix a dyadic \(n\ge 4\), \(K=\mathbb Q(\zeta_{2n})\), \(R=\mathbb Z[\zeta_{2n}]\), \(F=K^+\), and \(\tau=\operatorname{Tr}_{K/\mathbb Q}/n\). The actual scalar extension is \(\Gamma=R\otimes_{\mathbb Z}\Lambda\). It is not a saturation of the value image.

Let \(h\) be a positive \(K\)-Hermitian form with integral ordinary form \(\tau(h)\) on \(\Gamma\). For a nonzero rational tag \(w\in\Lambda\) suppose

\[
\prod_{\text{real embeddings }\sigma\text{ of }F}h_\sigma(w,w)<2.
\]

In an actual \(\mathbb Z\)-basis of \(\Lambda\), all \(h_{ij}\) lie in \(R\). Indeed integrality of all pairings after multiplying a basis vector by each \(r\in R\) gives \(\tau(rh_{ij})\) integral; the normalized-trace dual of \(R\) is \(R\), because its power basis is orthonormal. Put \(a=h(w,w)\). It lies in \(\mathcal O_F\) and is totally positive. Its norm is the displayed product, a positive integer strictly below two, hence one. Therefore \(a\) is a unit. The form \(h/a\) remains positive and integral over \(R\). Now define

\[
Q(x,y)=\tau(h(x,y)/a),\qquad x,y\in\Lambda\otimes\mathbb Q.
\]

This is rational, symmetric, positive definite and integral on \(\Lambda\), with \(Q(w,w)=1\). The trace removes any imaginary skew part. Conversely any rational integral \(Q\) giving \(w\) unit norm extends by scalar multiplication to an integral marked metric on \(\Gamma\) with local product one.

If \(h=\sum_i\alpha_i M_i\) for a fixed rational symmetric dictionary \(M_i\), then

\[
Q=\sum_i\tau(\alpha_i/a)M_i.
\]

Thus descent preserves the homogeneous rational linear family. When the \(M_i\) are PSD and the \(\alpha_i\) totally positive, the descended weights are positive rational. No bound on the unknown unit or its coordinates is required: descent proves an existence implication, while the separate rational metric search supplies and prices its own witness. It is not a trace estimate on the original \(h\).

For the two-form coverage premise, this proves the exact equivalence between ordinary unit existence and field-product existence in its homogeneous cone. More general field-valued dictionaries can still require the marked-line machinery in the classical-foundations chapter. The simplification here must not be transferred beyond its stated rational-family hypotheses.

## 4. Why an ordinary unit is returned, even with sound incomplete outputs

For a positive integral Gram on \(\Lambda\) of rank \(P\), each unit vector \(w\) spans a rank-one unimodular orthogonal summand: projection \(x\mapsto Q(x,w)w\) preserves \(\Lambda\), since all pairings are integral. Conversely every rank-one unimodular summand has exactly two unit generators.

The primary integral-lattice algorithm has two relevant outputs. First, a Las Vegas quantum stage acquires \(P\) independent dual vectors of lengths at most \(12P\), at expected cost \(T(P,\beta)\). Second, using that advice and \(\epsilon\), a uniform quantum stage returns pairwise orthogonal valid unimodular summands; with probability at least \(1-\epsilon\) these are all indecomposable unimodular summands. Select rank-one outputs and their two unit generators. There are at most \(2P\); every returned unit is valid even on an incomplete run. An omitted unit need not be detectable.

The [classical chapter](CLASSICAL_FOUNDATIONS.md) proves the projection algebra, exact extraction, incomplete-list soundness and amplification. The [Gaussian chapter](GAUSSIAN_CLASS_STATE.md) supplies the actual finite class state and its preparation error. The [subgroup chapter](SUBGROUP_RECOVERY.md) constructs coherent conversion and generator recovery with explicit copy and error counts; the [integral decoder](INTEGRAL_DECODER.md) fixes their simultaneous parameters and proves strict half-radius decoding. The [Fourier/bootstrap chapter](DUAL_GAUSSIAN_BOOTSTRAP.md) proves the finite Fourier step and acquires short dual advice from the original Gram. These give a complete proof of Theorem A, including its quantum subroutine, rather than an HSP or Gaussian oracle substitution.

Allocate error across the finite metric bank and use fresh circuits. Unit tests, original-line readers and original-coordinate checks never turn a false tag into a nonlattice word. They do not certify absence after incomplete output. Minimum correctness follows from coverage and the joint completeness event.

## 5. An elementary finite bank hits every unit success in a two-form cone

Let \(A\) and \(B\) be independent rational PSD forms on the actual lattice \(\Lambda\), with \(A+B\) positive definite. Generate the rational row lattice \(C\) from all pairs \((A_{ij},B_{ij})\) in an actual basis of \(\Lambda\). A weight vector \(w=(u,v)\) gives an integral form exactly when \(w\) belongs to \(W=C^\#\), because integrality requires every bilinear Gram entry to be an integer. Rational normal forms acquire a basis of this full rank-two lattice.

Choose a positive integer \(D_0\) clearing the denominators of that basis, and put \(M=D_0 W\subset\mathbb Z^2\). This is the actual scaled weight lattice, not a saturation. Let \(\Delta=[\mathbb Z^2:M]\). Its binary length is polynomial in the input size, although \(\Delta\) itself need not be small. The adjugate identity gives \(\Delta e_1,\Delta e_2\in M\).

We construct a finite bank without knowing any successful weight or target. Partition the integer interval \([1,\Delta]\) into

\[
I_j=[2^j,\min(2^{j+1}-1,\Delta)],\qquad 0\le j\le\lfloor\log_2\Delta\rfloor.
\]

For every rectangle \(I_i\times I_j\) meeting \(M\), acquire one actual point \(p\) in that intersection and include the metric \(Q_p=(p_1/D_0)A+(p_2/D_0)B\). There are at most \((1+\lfloor\log_2\Delta\rfloor)^2\) metrics. They are positive definite and integral; their weight heights are polynomial in the written input.

**Why the bank preserves every unit success simultaneously.** Suppose some positive \(w\in W\) gives a nonzero \(v\in\Lambda\) squared norm one. Set \(z=D_0 w\in M\). Reducing each \(z_i\) to the representative \(z_i'\in\{1,\ldots,\Delta\}\) modulo \(\Delta\) gives \(z'\in M\) with \(0<z_i'\le z_i\). Since \(A(v,v),B(v,v)\ge 0\), the corresponding metric has norm at most one on \(v\). It is positive integral, so that norm is exactly one.

Let \(p\) be the bank point in the dyadic rectangle containing \(z'\). Each \(p_i<2z_i'\). At least one of \(A(v,v),B(v,v)\) is positive because \(A+B\) is positive definite. Therefore

\[
0<Q_p(v,v)<2Q_{z'/D_0}(v,v)=2.
\]

The left side is a positive integer, hence one. This proves simultaneous preservation for every successful nonzero lattice vector, including every tag. Neither the reductions of \(z\) nor the evaluations on \(v\) are performed by the algorithm; they prove that its target-independent bank works.

Here is an elementary exact construction of the points \(p\). Write the integer column HNF of \(M\) as the basis \((a,0),(b,c)\), with \(a,c>0\) and \(0\le b<a\). Thus \(\Delta=ac\), and its points are \((a s+b t,c t)\). For an integer rectangle \([L_1,U_1]\times[L_2,U_2]\), put

\[
t_0=\lceil L_2/c\rceil,\qquad t_1=\lfloor U_2/c\rfloor,\qquad n=t_1-t_0+1.
\]

If \(n\le 0\) the rectangle is empty. Otherwise the number of its \(M\)-points is

\[
F(n,a,-b,U_1-b t_0)-F(n,a,-b,L_1-1-b t_0),\tag{5.1}
\]

where \(F(n,m,A,B)=\sum_{i=0}^{n-1}\lfloor(Ai+B)/m\rfloor\). This expression counts the allowed integers \(s\) separately for each \(t=t_0+i\). It is an exact integer count, not a lattice-volume approximation.

For completeness, \(F\) is computed by a Euclidean recursion. For \(n=0\) return zero. Write \(A=q_A m+A_0\) and \(B=q_B m+B_0\) with \(0\le A_0,B_0<m\), using mathematical floor division even when \(A\) or \(B\) is negative. Then

\[
F(n,m,A,B)=q_A n(n-1)/2+q_B n+F(n,m,A_0,B_0).
\]

The last term is zero if \(A_0=0\). Otherwise let \(Y=\lfloor(A_0(n-1)+B_0)/m\rfloor\). Counting the integer levels \(y=1,\ldots,Y\) under each column gives

\[
F(n,m,A_0,B_0)=nY-F(Y,A_0,m,m-B_0+A_0-1).\tag{5.2}
\]

Indeed the contribution of a fixed level \(y\) is \(n-\lceil(my-B_0)/A_0\rceil\). Summing these contributions is (5.2), with the new summation index \(y-1\). The modulus has decreased from \(m\) to \(A_0\); after the next division the moduli follow the Euclidean algorithm. This proves termination in \(O(\log(2m))\) divisions. All counts and intermediate integers here have polynomial binary length; no loop runs over the numerical \(\Delta\) or over all \(t\).

A positive count in (5.1) yields a witness by binary search on the integer \(t\) interval, retaining a half whose exact count is positive. After \(O(\log(2\Delta))\) count calls, one \(t\) remains. The least integer \(x\ge L_1\) satisfying \(x\equiv b t\pmod a\) is then \(x=L_1+((b t-L_1)\bmod a)\), and positivity of the count ensures \(x\le U_1\). Return \(p=(x,c t)\). The HNF, all dyadic cells, each count recursion and every witness thus have polynomial written-bit cost. This replaces an integer-hull oracle by an explicit algorithm.

If \(A\) and \(B\) are dependent, their positive combinations lie on the ray through \(Q_0=A+B\). If \(Q_0\) is positive definite, divide it by the rational gcd of all its bilinear Gram entries to obtain the primitive integral form on that ray. Every other positive integral form on the ray is a positive integer multiple of this one, so it alone preserves all unit successes. If \(A+B\) is singular, no positive combination is positive definite.

Apply ordinary unit listing and the exact original-line reader to every bank metric. Under the coverage premise one original minimum has a unit tag for a cone, and hence for a bank metric. The completeness event supplies that tag, and the reader returns its original direction. Every accepted output is checked in the original lattice and metric; selecting the least original energy gives an original minimum. This proves the conditional recovery theorem without an integer-hull import. It does not prove that some source-derived cone succeeds on every input.

## Provenance and working status

Chapters 2–6 develop the ordinary integral algorithm of [*Galactic quasi-polynomial quantum algorithms for integral and module lattices*](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/papers/01-quasi-polynomial-quantum-algorithms.pdf). The proof begins with the [finite group](CLASSICAL_FOUNDATIONS.md) and the [Gaussian class state](GAUSSIAN_CLASS_STATE.md), then uses [subgroup recovery](SUBGROUP_RECOVERY.md) in the [integral decoder](INTEGRAL_DECODER.md). The [dual Gaussian construction](DUAL_GAUSSIAN_BOOTSTRAP.md) supplies the decoder's short-vector advice. The standard algorithmic prerequisites are finite-gate compilation and polynomial-time exact integer linear algebra.

The descent in this introduction uses §0 of [Finite reading labels and one-sign integral shear metrics](../research-audits/global-unconditional-audit-2026-12-06/FINITE_READING_LABELS_AND_ONE_SIGN_INTEGRAL_SHEAR_METRICS.md). The two projective constructions are developed in [Full-coordinate Veronese values](../research-audits/global-unconditional-audit-2026-12-06/FULL_COORDINATE_VERONESE_VALUES_AND_PRIMITIVE_ORIGINAL_LINE_READOUT.md) and [Compressed odd-power tags](../research-audits/global-unconditional-audit-2026-12-06/COMPRESSED_ODD_POWER_TAGS_PRIMITIVITY_AND_PROJECTIVE_READOUT.md). To apply either construction to unrestricted exact search, one still needs to prove that its hypotheses hold for some shortest vector of every input.
