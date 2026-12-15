# Exact canonical filtrations by elementary modifications

Alexander Kolpakov — Advent 2026

**WORKING MANUSCRIPT — Chapter 31.** This chapter completes the exact `Find/Verify` construction of primary Section 24 from the proved shape bootstrap, two-stage `Approx` assembly and field-tower oracle construction. A fixed residue-field modification amplifies an arbitrarily small slope gap. The construction produces finite integral-form certificates, and the verifier uses only deterministic exact arithmetic. The quantum sampler is substituted only after the classical conditional-cost and original-height bounds have been proved.

The immediate dependencies are [Chapter 28](SHAPE_ERROR_POTENTIALS_AND_TWO_STAGE_CONTRACTION.md) for shape inequalities, [Chapter 29](TWO_STAGE_APPROXIMATION_AND_CANONICAL_POLYGON.md) for the actual approximation assembly, and [Chapter 30](RANK_TWO_ORACLES_AND_FIELD_TOWER_INDUCTION.md) for the rank-two field tower. No exact current-field filtration is used to construct any of those dependencies. This unit does not claim unrestricted exact shortest-vector search merely from computing a canonical filtration.

## 1. Input, normalized degrees and the completed approximation interface

Let \(\Lambda\) be a written marked module lattice of ring degree \(n\), a power of two, and native rank \(k\) over \(R=\mathbb Z[\zeta]/(\zeta^n+1)\). Its ordinary rank is \(kn\), its rational Gram is positive, and its mark is an isometry satisfying \(\zeta^n=-1\). Let \(\beta\) be its total binary encoding length.

Put \(N=\lceil n/2\rceil\), \(E=E_N\), the real subfield of the \(4N\)-th cyclotomic field, and \(\mathcal O\) its integers. The underlying group of \(\Lambda\) becomes an \(\mathcal O\)-module \(U\) of rank

\[
\delta=\frac{kn}{N}\le 2k.
\tag{1}
\]

For \(n\ge 2\), \(\theta=\zeta+\zeta^{-1}\) acts as the generator of \(E\). Its eigenspaces are orthogonal. On the eigenspace for a real place \(v\), put \(h_v=N\) times the original scalar product. Then

\[
\begin{aligned}
 q_\Lambda(x)&=\frac{1}{N}\operatorname{Tr}_{E/\mathbb Q}\bigl(h(x,x)\bigr),\\
 \operatorname{tr}\bigl(a\,h(x,y)\bigr)&=\langle ax,y\rangle
       \qquad(a\in E),
\end{aligned}
\tag{2}
\]

where \(\operatorname{tr}=\operatorname{Tr}_{E/\mathbb Q}/N\). The trace pairing is nondegenerate, so rational linear algebra recovers the \(E\)-valued \(h\) from the rational right side. Integer module algorithms give a pseudo-basis \(U=\bigoplus_i\mathfrak a_i e_i\) in polynomial time and original height. For \(n=1\) the same statement means \(E=\mathbb Q\) and \(U=\Lambda\).

The canonical filtrations of this \(\mathcal O\)-lattice and the original ordinary marked lattice are the same. Indeed, every term of the ordinary canonical filtration is fixed by every isometry, hence by the mark and \(\mathcal O\). Each ordinary semistable successive quotient is semistable among its \(\mathcal O\)-submodules. The ordinary normalized determinant of an \(\mathcal O\)-lattice \(M\) is

\[
\operatorname{nd}(M)=c_N\exp\!\left(-\frac{\deg M}{\operatorname{rk}_{\mathcal O}M}\right),
 \qquad c_N=2^{(1-1/N)/2},
\tag{3}
\]

so the successive native slopes have the required strict order. Uniqueness of the canonical filtration gives the assertion. Its terms are therefore \(R\)-stable when returned to the original marked lattice, even though intermediate modifications below need not be \(R\)-stable.

Normalized degree is specified exactly by

\[
r_M=\exp(-2N\deg M)
 =\operatorname{N}\!\left(\prod_i\mathfrak a_i\right)^2
   \operatorname{N}\!\left(\det(h(e_i,e_j))\right)\in\mathbb Q_{>0}.
\tag{4}
\]

Degrees themselves may be logarithms; the positive rationals \(r_M\) are computed exactly. Slopes and convex hulls will be compared through products of these rationals.

We use the proved, now closed approximation algorithm. On an arbitrary written rank-\(\delta\) \(\mathcal O\)-lattice \(V\) with \(E\)-valued metric and rational \(0<\eta\le1\), \(\mathrm{Approx}(V,\eta)\) has the following properties.

* Every completed output consists of a chain \(C\) of canonical terms containing \(0\) and \(V\), an integer \(m\) with \(\delta^2\le m\le C\delta^2\log(2\delta N/\eta)/\eta\), and integral positive forms \(\phi_g\) on the actual flag lattices \(L_{m\omega_g}(V)\), \(0<g<\delta\).
* Those forms obey \(\phi_g\preceq \exp\!\bigl(2m(p_C(g)+3\eta/16)\bigr)T\). Consequently \(p_C\le p_V\le p_C+3\eta/16\).
* With the history-conditioned Gaussian oracle, it terminates almost surely. For \(m_*=\left\lceil(2N/\eta)^{C\delta^2}2^{C\delta^4}\right\rceil\), its conditional expected outside-sampler work is at most \(2^{C\log^2(2N)}(m_*\beta_V)^C\), sampling calls count as one, and every sampling instance has rank at most \(m_*\) and at most \((m_*\beta_V)^C\) bits.

These are outputs of the explicit two-stage construction and the well-founded lower-field tower, not assumptions about the existence of small forms. In particular they hold for \(V\) not arising from a cyclotomic marked lattice. This matters because the modified lattices \(U_S\) below can fail to be stable under \(\zeta\).

## 2. A deterministic verifier for a polygon certificate

Let \(V\) be a written rank-\(\delta\) \(\mathcal O\)-lattice, \(\delta\ge2\). A proposed polygon certificate consists of a finite set \(C\) of saturated submodules, including \(0\) and \(V\), an integer \(m\), and symmetric matrices \(\phi_g\) on \(L_{m\omega_g}(V)\). Matrices use dense entry encodings in the compact flag basis; sparse shorthand is not a certificate encoding. A submodule is represented by a field basis of its span; its actual lattice is the intersection of \(V\) with that span, obtained by HNF. Let \(p_C\) be the least concave function above the corresponding rank-degree points. The certificate has tolerance \(\eta\) if every \(\phi_g\) takes values in \(\mathcal O\), is positive at every real place, and satisfies

\[
\phi_g \preceq \exp\!\bigl(2m(p_C(g)+\eta)\bigr)\,T
 \qquad(0<g<\delta).
\tag{5}
\]

Weak duality on the saturated flag line of any rank-\(g\) submodule \(W\) gives \(2m\deg W\le \log\|\phi_g\|_T\). Thus (5) implies

\[
p_C\le p_V\le p_C+\eta.
\tag{6}
\]

This soundness statement does not require \(C\) itself to consist of canonical terms. The concave majorant of arbitrary saturated submodule points is sufficient.

**Lemma 1 (slack verifier).** There is a deterministic algorithm, polynomial in the entire written input, which accepts only certificates satisfying (5), and accepts every certificate satisfying the stronger bound with \(3\eta/4\) in place of \(\eta\) and \(m\ge\delta^2\).

**Proof.** Reject malformed field bases, dependent claimed basis lists, missing endpoints, \(m<\delta^2\), and wrongly sized or nonsymmetric matrices. Parsing and dimension checks precede the potentially large flag-lattice computation. For the rectangular shape \(m\omega_g\), the Weyl dimension product contains the factor \(1+m\) from the adjacent pair \(g,g+1\); hence \(\operatorname{rk}L_{m\omega_g}\ge m+1\). A purported matrix with that dimension needs at least that many written entries. If \(m\) or the dimension exceeds what the input can contain, reject without constructing a huge matrix. Length headers larger than the remaining input are likewise rejected immediately.

For the remaining cases, the numerical \(m\) is bounded by the total input length. The proved rectangular compact-lattice construction computes the actual flag lattice in time polynomial in its rank and source height when \(m\ge\delta^2\). There is no expansion into the full ambient tensor power.

Compute each \(r_W\) from (4). The upper hull of the rank-degree points is obtained by exact comparisons of slopes. For example, a comparison between two adjacent secant slopes is a sign test for an integer linear combination of three degrees, with coefficients bounded by \(\delta\). After multiplying by \(-2N\) and exponentiating, it becomes a comparison of rational products \(r_W\) raised to those integer powers. No approximate sign decision is needed, however close the slopes are.

If \(W_1,W_2\) are the consecutive hull vertices surrounding rank \(g\), then

\[
\begin{aligned}
 2m\,p_C(g)&=-\frac{m}{N}\bigl(q_1\log r_{W_1}+q_2\log r_{W_2}\bigr),\\
 q_1,q_2&\ge 0,\qquad q_1+q_2=1,
\end{aligned}
\tag{7}
\]

with rational \(q_i\) of denominator at most \(\delta\). Compute a rational \(y\) within \(m\eta/16\) of \(2m\,p_C(g)+(7/4)m\eta\). Then compute a positive rational \(c_g\) with \(|\log c_g-y|\le\eta/32\), using a certified exponential approximation, for example with relative error at most \(\eta/64\). Since \(m\ge1\), the total logarithmic error is at most \(3m\eta/32\), strictly inside the margin \(m\eta/4\). Therefore

\[
2m\bigl(p_C(g)+3\eta/4\bigr)\le \log c_g\le 2m\bigl(p_C(g)+\eta\bigr).
\tag{8}
\]

All logarithms in (7) are of positive rationals. Their approximation cost is polynomial in the original bit lengths and \(\log(1/\eta)\). The absolute magnitude of \(\log c_g\) is polynomial in the verifier's input length, because numerical \(m\) and the written submodule data are bounded by that length. Thus \(c_g\) has a polynomial-size rational encoding even if its value is very large or very small.

Test \(\mathcal O\)-valuedness in the actual inverse coefficient ideals. Test positivity and \(\phi_g\preceq c_g T\) through the ordinary rational trace form. An \(E\)-valued symmetric form is positive or semidefinite at every real place exactly when its normalized-trace form has that property; rational matrix algorithms decide it exactly. Accept precisely when all these tests pass. Equations (8) give both implications of the lemma. □

The slack is intentional. A verifier need not decide an equality involving an exponential of an arbitrary rational tolerance. It checks an exact rational matrix inequality strictly between the two prescribed bounds.

**Height facts.** For a fixed source \(V\) of \(\beta_V\) bits and numerical \(m\), a certificate's positive integral matrices have at most

\[
\bigl((1+m)^{\delta^2}\beta_V\bigr)^C\ \text{bits}.
\tag{9}
\]

Indeed \(p_C\le p_V\), and all saturated submodule degrees are at most \(\beta_V^C\). Thus \(\phi_g\preceq \exp\!\bigl(2m(\beta_V^C+1)\bigr)T\). The actual group of \(\mathcal O\)-valued symmetric forms is a fixed rational lattice with polynomial-height denominator, so this magnitude bound controls its coefficients. The compact flag-lattice encoding has the size in (9). A true canonical term \(Y\) has \(\deg Y=p_V(\operatorname{rk}Y)\ge\min(0,\deg V)\ge-\beta_V^C\). The bounded-degree HNF estimate gives an actual term encoding of \(\beta_V^C\) bits. The argument is geometric and algebraic; it does not assume an algorithm already knows the filtration.

## 3. Elementary modifications at an arbitrary prime

The geometric argument in this section works over the integers \(\mathcal O\) of any number field \(E\) of degree \(N\), for any prime ideal \(\mathfrak p\) of residue size \(q\). Write

\[
F=\mathcal O/\mathfrak p,\qquad \varpi=\frac{\log q}{N}.
\]

Metrics need not be \(E\)-valued for this geometric statement. For an \(F\)-subspace \(S\) of \(U/\mathfrak p U\) let \(U_S\) be its preimage in \(U\), with the original metric. For a saturated \(\mathcal O\)-submodule \(W\) of \(U\), write \(S_W\) for its image in \(U/\mathfrak p U\).

Every saturated submodule of \(\mathfrak p U\) has the form \(\mathfrak p Y\) for a saturated submodule \(Y\) of \(U\), and conversely. The following identities hold also for nonfree modules.

\[
\begin{aligned}
 \deg(\mathfrak p Y)&=\deg Y-(\operatorname{rk}_{\mathcal O}Y)\varpi,\\
 \dim_F S_W&=\operatorname{rk}_{\mathcal O}W,\qquad U_{S_W}=W+\mathfrak p U,\\
 W'\cap U_{S_W}&=W+\mathfrak p W'\qquad(W\subseteq W'\text{ saturated in }U).
\end{aligned}
\tag{10}
\]

To prove them, use projectivity of a saturated quotient over the Dedekind domain \(\mathcal O\). There are module complements with \(W'=W\oplus W_1\) and \(U=W'\oplus W_2\). Thus \(W+\mathfrak p U=W\oplus\mathfrak p W_1\oplus\mathfrak p W_2\), and intersection with \(W'\) gives the last equality. Also \(W\cap\mathfrak p U=\mathfrak p W\). Local freeness proves \(\dim_F(W/\mathfrak p W)=\operatorname{rk}_{\mathcal O}W\). The same decomposition, or localization, identifies \(\mathfrak p U\cap EY=\mathfrak p Y\). Finally \(\bigwedge^g(\mathfrak p Y)=\mathfrak p^g\bigwedge^g Y\), so the norm of its coefficient ideal is multiplied by \(q^g\), proving the degree shift. Twisting by \(\mathfrak p\) shifts every slope by \(-\varpi\) and preserves semistability.

**Lemma 2 (gap amplification).** Let \(0=M_0\subsetneq\cdots\subsetneq M_s=U\) be the canonical filtration, with successive slopes \(\mu^{(1)}>\cdots>\mu^{(s)}\). If \(W=M_i\) is a nonzero proper term and \(S=S_W\), the canonical filtration of \(U_S=W+\mathfrak p U\) is

\[
0=M_0\subsetneq\cdots\subsetneq M_i=W
 \subsetneq W+\mathfrak p M_{i+1}\subsetneq\cdots\subsetneq W+\mathfrak p M_s=U_S.
\tag{11}
\]

Its successive slopes are

\[
\mu^{(1)}>\cdots>\mu^{(i)}>\mu^{(i+1)}-\varpi>\cdots>\mu^{(s)}-\varpi.
\tag{12}
\]

**Proof.** The terms of (11) are \(M_\ell\cap U_S\) and are therefore saturated in \(U_S\). For \(\ell\le i\) the corresponding quotient is unchanged. For \(\ell>i\), projection \(M_\ell\to Q_\ell=M_\ell/M_{\ell-1}\) sends \(W+\mathfrak p M_\ell\) onto \(\mathfrak p Q_\ell\) and has kernel \(U_S\cap M_{\ell-1}\). The real spans of \(M_\ell\cap U_S\) and \(M_\ell\) are equal, so the quotient metric is exactly the metric on \(\mathfrak p Q_\ell\). This quotient is semistable and its slope is \(\mu^{(\ell)}-\varpi\) by (10). The slopes in (12) are strictly decreasing. The characterization and uniqueness of the canonical filtration prove the lemma. □

At rank \(g=\operatorname{rk}W\) the new slope gap is the old positive gap plus \(\varpi\), and is therefore strictly greater than \(\varpi\). No lower bound on the old gap is needed. The unknown \(W\) is not used to choose a single modification: the algorithm will enumerate all \(S\) in a finite vector space.

## 4. Recovering every term from approximate polygons

**Theorem 3 (finite recovery).** Suppose \(0\le\eta<\varpi/2\). For every nonzero proper \(S\subset U/\mathfrak p U\), let \(C_S\) be any finite set of saturated submodules of \(U_S\) containing \(0\) and \(U_S\), with

\[
p_{U_S}\le p_{C_S}+\eta.
\tag{13}
\]

Form the candidates \(0,U\) and every \(U\cap EX\) for \(X\) in \(C_S\). Then the upper convex hull of their rank-degree points is the canonical polygon \(p_U\). The candidates at its strict vertices are exactly the canonical terms.

**Proof.** Let \(W\) be a true nonzero proper term and \(S=S_W\). Equation (10) makes this a nonzero proper residue subspace. In \(U_S\), Lemma 2 gives \(W\) a gap greater than \(\varpi>2\eta\). A polygon approximation with error \(\eta\) must contain every canonical term whose gap exceeds \(2\eta\). For clarity, if rank \(g\) has such a gap, then \(p_{C_S}(g)\) is strictly above the midpoint of its neighboring values, because \(p_{U_S}-\eta\le p_{C_S}\le p_{U_S}\). Thus \(g\) is a vertex forced by one of the listed submodules. Its degree satisfies the strict canonical-term criterion, so that listed submodule is \(W\) itself. Hence \(W\) belongs to \(C_S\) and \(U\cap EW=W\) is a candidate.

Conversely every candidate is a saturated submodule of \(U\), so its point lies on or below \(p_U\). Since every true vertex is among the candidates, their upper hull equals \(p_U\). A saturated submodule attaining a strict vertex of \(p_U\) is uniquely the canonical term of that rank: intersection and sum with the canonical term would otherwise contradict the strict neighboring-slope inequality. Duplicate candidates are compared and removed by HNF. Points on straight portions of the upper boundary are not inserted as extra terms. □

This proof permits arbitrary sets \(C_S\) in the certificate, not only honest approximation outputs. That is what makes deterministic verification independent of the randomized producer.

The number of subspaces of \(F^\delta\) is bounded by

\[
\sum_{g=1}^{\delta-1}4q^{g(\delta-g)}<4\delta\,q^{\delta^2/4}
\tag{14}
\]

after omitting endpoints. Indeed the Gaussian binomial product is at most \(q^{g(\delta-g)}\prod_{j\ge1}(1-q^{-j})^{-1}<4q^{g(\delta-g)}\). A concrete enumeration uses reduced row-echelon bases: enumerate pivot positions and free entries in a fixed order. Each such basis is produced once, and there is polynomial delay between outputs, including at the endpoints of the enumeration. The number in (14) is charged numerically.

## 5. The norm-two prime and original-height construction of \(U_S\)

Return to \(\mathcal O=\mathcal O_N\). If \(\theta=z+z^{-1}\) for a primitive \(4N\)-th root \(z\), let \(C_N\) be its monic minimal polynomial, characterized by \(C_N(y+y^{-1})=y^N+y^{-N}\). Then \(C_N(2)=2\), so

\[
\mathfrak p=(2-\theta)\mathcal O,\qquad
 \operatorname{N}\mathfrak p=2,\qquad \mathcal O/\mathfrak p=\mathbb F_2.
\tag{15}
\]

This includes \(N=1\), where \(\theta=0\) and \(\mathfrak p=2\mathbb Z\). The prime is explicit and no integer or ideal factorization is required. Its degree shift is \(\varpi=\log(2)/N\).

In a written pseudo-basis \(U=\bigoplus_i\mathfrak a_i e_i\), choose an element \(x_i\) from the given ordinary basis of \(\mathfrak a_i\) that is not in \(\mathfrak p\mathfrak a_i\). Such an element exists because \(\mathfrak a_i/(\mathfrak p\mathfrak a_i)\) is one-dimensional over \(\mathbb F_2\). Membership is decided by HNF. The images of \(x_i e_i\) form a basis of \(U/\mathfrak p U\).

For each nonzero proper binary subspace \(S\), generate \(U_S\) by \(\mathfrak p U\) and the linear combinations of the \(x_i e_i\) representing a reduced row-echelon basis of \(S\). Exact integer HNF and the module-coordinate conversion give the actual lattice and restricted original metric. In particular

\[
[U:U_S]=2^{\delta-\dim_F S}.
\tag{16}
\]

Each \(U_S\) is built afresh from \(U\), not by repeated transformations of the preceding one. The generators, HNF, field chart and metric have \(\beta^C\) bits, uniformly in \(S\). The index contributes only \(O(\delta)\) bits. The metric remains \(E\)-valued, so the already proved general-\(\mathcal O\) algorithm applies. It is not necessary, and is generally false, that \(\zeta\) preserve each \(U_S\).

Use the following two tolerances.

\[
\eta_{\mathrm{Approx}}=\frac{1}{N},\qquad
 \eta_{\mathrm{Verify}}=\frac{1}{3N}.
\tag{17}
\]

The verifier tolerance satisfies \(2\eta_{\mathrm{Verify}}<\log(2)/N\), since \(2/3<\log 2\). The approximation certificates have error \(3/(16N)\), and

\[
\frac{3}{16N}\le\frac34\,\eta_{\mathrm{Verify}}=\frac{1}{4N}.
\tag{18}
\]

Thus every honest output lies strictly inside the verifier's acceptance range, while every accepted output is strong enough for Theorem 3. The separation in (18) avoids any equality test at a transcendental threshold.

## 6. The complete Find and Verify algorithms

If \(\delta=1\), the only canonical chain is \(0\subsetneq U\). `Find` returns the corresponding original chain and the empty certificate. `Verify` accepts exactly that chain with that empty certificate. The remaining description assumes \(\delta\ge2\).

Fix the deterministic subspace order from Section 4, used by both algorithms. All lists and matrices use self-delimiting encodings. Each submodule is represented by the lexicographically first field-independent subfamily of its canonical HNF basis; saturation is always taken in the indicated ambient lattice.

**Find.**

1. For every nonzero proper \(S\subset U/\mathfrak p U\), compute \(U_S\) and execute \(\mathrm{Approx}(U_S,1/N)\), with the proved tower implementation of its rank-two calls. Retain its returned chain \(C_S\), exponent \(m_S\) and certificate matrices.
2. Concatenate these records, in the fixed subspace order, into a string \(\pi\). Form all candidates \(U\cap EX\) from the recorded submodules \(X\), together with \(0,U\). Compute their exact upper hull by rational norm-product slope comparisons. Return its strict-vertex chain to the original \(\Lambda\) coordinates.
3. Execute `Verify` on the original input, that chain and \(\pi\). Return them only if it accepts. If it rejects, repeat the entire procedure. Under the proved primitive contracts, every completed pass is accepted the first time; this final check enforces soundness as an implementation boundary.

**Verify.**

1. Convert the original marked input to \(U\). Enumerate \(S\) in the fixed order. Before computing the next large record, require that some certificate input remains; parse the next chain \(C_S\), integer \(m_S\) and matrices with bounded length checks. Compute \(U_S\) and run Lemma 1 with tolerance \(1/(3N)\). Reject if parsing or any check fails. Reject an early end or extra bits after the last record.
2. Compute the original candidates and their upper hull exactly, as in `Find`. Accept if and only if the claimed original chain is the chain of strict-vertex candidates. Compare the actual lattices by HNF in the original basis, not by equality of field spans alone.

This verifier is polynomial in its total input length, including malformed inputs and growing \(k\). Although the total universe of \(S\) may be exponential in \(\delta^2\), each reached \(S\) requires a nonempty certificate record. The algorithm stops when that record is missing. The subspace enumerator has polynomial delay, and there are at most as many processed records as input bits. The matrix-size safeguards of Lemma 1 prevent a short binary header from requesting a huge computation. Every remaining arithmetic operation is polynomial in the written source and processed record lengths.

If `Verify` accepts, (6) gives (13) at \(\eta=1/(3N)\) for every \(S\), so Theorem 3 proves that the claimed chain is exactly the canonical filtration of \(U\) and hence of \(\Lambda\). This correctness proof does not refer to any sampler, any probability bound, or the behavior of `Find`.

For every terminating `Find` execution, the proved `Approx` output satisfies (18) with \(m_S\ge\delta^2\). Lemma 1 therefore accepts each record and the computed hull is the unique correct chain. Thus verification accepts on its first completed invocation. In particular no malformed-oracle successful branch can return an incorrect chain. A bad sampling oracle may obstruct termination, which is separate from soundness.

## 7. Certificate size and expected classical work

There are fewer than \(4\delta\,2^{\delta^2/4}\) approximation calls. Their source encodings have \(\beta^C\) bits. The certificate exponent on each is at most

\[
m_\sharp\le C\delta^2 N\log(2\delta N^2)\le (2kn)^C.
\tag{19}
\]

Each returned \(C_S\) consists of canonical terms of \(U_S\) and has polynomial original-height encodings. Its matrices satisfy (9). Therefore the entire certificate and the output chain have

\[
|\pi|+|\mathrm{chain}|\le (2kn)^{Ck^2}\beta^C\ \text{bits}.
\tag{20}
\]

The exponent on \(\beta\) is absolute, independent of \(n,k\) and the number of modifications. The proof uses separate direct bounds on every \(U_S\), term and integral form; it never repeatedly raises a previous encoding bound to a new polynomial power.

Set

\[
M_*=\left\lceil (2n)^{Ck^2}\,2^{Ck^4}\right\rceil
\tag{21}
\]

with \(C\) sufficiently large. For \(\eta=1/N\) and \(\delta\le2k\), this dominates the degree, instance rank, rank-two query-height and subspace-count bounds of the closed approximation theorem. Thus every sampling instance in `Find` has rank at most \(M_*\) and at most \((M_*\beta)^C\) bits. Conditioned on the history before each modification, `Approx` has the proved expected bound. Include source construction, candidate saturation, hull arithmetic and the final verifier. Counting each sampling call as one step, the conditional bounds sum to

\[
\mathbb E\bigl[\text{steps of }\mathrm{Find}\bigr]
 \le 2^{C\log^2(2n)}(M_*\beta)^C.
\tag{22}
\]

No independence between different modification calls is assumed. The history determines whether a call occurs, and the bound for its conditional expected cost is uniform over that history. Every call terminates almost surely, and the number of modifications is finite, so the whole algorithm terminates almost surely for the Gaussian oracle.

Equation (22) pays for every subspace, including those that reveal no new term. The existence of a good \(S_W\) is used only to prove coverage, not to charge an unobserved successful branch at unit cost.

## 8. A deterministic bound on every execution prefix

To implement a clock around a randomized algorithm, an expectation alone is not a bound on the classical work between oracle or random-bit events. We give the needed prefix bound, including adversarial sampling answers of the allowed length.

For an algorithm \(A\) on a fixed written input let \(u(A)\) be the supremum, over all initial execution segments, of \(s/(I+1)\), where \(s\) is the number of classical bit steps and \(I\) the number of sampling calls and random-bit-generation events in that segment. In an oracle-parameterized algorithm, a rank-two call counts as one step and its answer is assumed correct and canonically encoded. A random-sign vector generation can be regarded as one event, with its polynomial bit cost included in \(s\).

Three elementary rules suffice.

1. A sequence of at most \(j_0\) components, each with \(u\le T\), has \(u\le j_0T\).
2. A sequence of components with \(u\le T\), where every completed component followed by another contains at least one counted event, has \(u\le2T\). A segment ending in component \(j\) has \(j\le I+1\) and at most \((I+j)T\) steps.
3. If \(u(A)\le T\) and every rank-two call is replaced by an algorithm \(B\) with \(u(B)\le T'\), the composed bound is \(u\le T(1+T')\). To see this, if \(s_0,I_0\) count only outer work, there are at most \(s_0\) child calls. Their combined work is at most \((I-I_0+s_0)T'\), while \(s_0\le(I_0+1)T\). Adding gives at most \((I+1)T(1+T')\).

For the explicit `Approx` assembly, deterministic loop counts and direct bit bounds are polynomial in \(X=N(2D+1)^{\delta^2}\beta\). Its remaining retry loops are rounding proposals, random-sign trials and improvement trials. Each such iteration contains a counted event, and its data have the uniform height bound already proved. The fixed algorithm collection has absolute nesting depth. Applying the first two rules inward to outward yields \(u(\mathrm{Approx})\le X^C\), with a correct abstract rank-two oracle.

At rank four and \(\eta=1\) the tower query heights reset to \((2N)^C\) independently of the old input length \(b\). The third rule therefore gives the same recurrence for \(u\) as for the conditional expected tower cost:

\[
u_1(b)\le b^c,\qquad
 u_N(b)\le (2Nb)^c\left[1+u_{N/2}\bigl((2N)^c\bigr)\right].
\tag{23}
\]

Descending the dyadic tower gives \(u_N(b)\le2^{C\log^2(2N)}b^C\). The original \(b\) exponent is not multiplied at each level. Combining the finitely many `Approx` calls, and using that every completed pass is accepted without an outer repeat, proves for every execution prefix of `Find`

\[
s\le (I+1)\,2^{C\log^2(2n)}(M_*\beta)^C.
\tag{24}
\]

This is a worst-prefix bound for all allowed sampling answers, not a high-probability bound. It ensures that a clock can account for inter-call work without an unpriced long deterministic interval. The same original-height reset that made the tower's expected recurrence valid makes (23) valid.

## 9. Sampler substitution, preprocessing and zero-error clocks

The proved ordinary quantum sampler has a preprocessing algorithm \(A_0\) for an integral Gram \(b\) and a sampling algorithm \(A_1\) for each valid instance \((b,S,c,\epsilon)\). \(A_0\) has expected cost and output length bounded by

\[
T(D,B)=2^{O(\log^2(2D))}B^C
\]

at ordinary rank \(D\) and input length \(B\). Both algorithms have this qubit bound, and \(A_1\) has this step bound in every execution. Conditioned on its stored preprocessing output and on all previous calls, its distribution satisfies the required total variation contract. Fresh random bits and fresh qubits at each call preserve the complete-history condition used throughout the proof.

Implement a sampling call by finding or creating the cached output of \(A_0\) for its exact integral Gram, then running \(A_1\) on the written instance. Charging a full fresh preprocessing bound for every call only increases the estimate; no reuse probability is assumed. From (21)–(22), the conditional expected work of each reached call is at most \(2^{C\log^2(2M_*)}\beta^C\). If \(I\) is the random number of calls, then

\[
\mathbb E\!\left[\sum_i \mathrm{cost}_i\right]\le T_{\max}\,\mathbb E[I],
\tag{25}
\]

because the history before call \(i\) determines whether it occurs and bounds its expected cost uniformly. Together with the classical work bound, this gives total expected counted work at most

\[
T_*=2^{C\log^2(2M_*)}\beta^C.
\tag{26}
\]

The preprocessing dictionary stores classical data. For example, deterministic lookup by comparing Gram encodings is polynomial in their written lengths and the number of prior calls. Such bookkeeping need not be assumed constant time. Under a clock, (24) and the stored-output bounds give a fixed polynomial bound on all uncounted bookkeeping in the source parameters and the number of counted steps; enlarging the absolute constant in (26) absorbs it.

Choose an explicit upper bound of the form (26) for the expected counted work, including actual preprocessing steps. Stop an execution as soon as its counted work exceeds twice this bound, returning `failure`. If preprocessing itself has not finished by that point, interrupt it as well. Markov's inequality bounds the probability of timeout by \(1/2\). The total work, including classical bookkeeping and clock updates, is bounded in every execution by \(2^{C\log^2(2M_*)}\beta^C\) after increasing \(C\). Equivalently one may count the events in (24), each \(A_1\) execution and each completed \(A_0\) execution, charging a long \(A_0\) run its elapsed steps up to the cutoff; the same prefix argument supplies the deterministic overhead bound.

Every non-failure output has passed the deterministic verifier and is therefore correct. This is zero error with recognized failure, not a claim of deterministic successful termination. Repeating the bounded procedure with fresh randomness gives failure probability at most \(2^{-t}\) after \(t\) attempts, conditionally on every previous failed attempt. The correctness guarantee needs no probability estimate.

Between calls only classical information is retained. Consequently the live quantum workspace is bounded by the largest one-call workspace, which is at most \(2^{C\log^2(2M_*)}\beta^C\). It is not multiplied by the number of stored preprocessing records. Their classical storage and access costs have already been charged.

For fixed \(k\), \(\log M_*=O(\log(2n))\), so the result is strict \(2^{O_k(\log^2(2n))}\operatorname{poly}(\beta)\). More generally (21) gives \(\log M_*=O(k^2\log(2n)+k^4)\); these rank dependencies must be retained. At no point is a bound quasipolynomial in the total original bit length substituted for a fixed polynomial dependence on \(\beta\).

## 10. Existence and classical use of certificates

The deterministic verifier and the size bound do not require the quantum sampler to be assumed as an oracle for existence. One may construct a bounded-output Gaussian oracle abstractly. On an ordinary rank-\(D\) instance, let \(y\) have the ideal dual Gaussian law and put \(x=\log(16D)\). The standard one-dimensional tail bound at each primal basis vector \(e_i\) gives, simultaneously except with probability less than \(1/8\),

\[
|(y-c)(e_i)|^2\le x\, S(e_i,e_i),\qquad 1\le i\le D.
\tag{27}
\]

Condition that law on these inequalities. The change in total variation is less than \(1/8\), hence at most either requested error \(1/8\) or \(1/4\). The coordinates \(y(e_i)\) are integers. The rational center, diagonal values \(S(e_i,e_i)\), and (27) bound their total bit length by \(B^{c_s}\) for one sufficiently large fixed \(c_s\). This is an existence construction, not an algorithm that this chapter charges as efficient sampling.

With that oracle, the classical `Find` theorem terminates almost surely. Therefore at least one completed execution exists, and its output provides a certificate \(\pi\) satisfying (20). The verifier is independent of \(c_s\) and of the sampling distribution. This proves finite certificate existence directly, in addition to the constructive quantum route.

For any fixed bound on native rank \(k\), these certificates have polynomial length in \(\beta\). They certify semistability and its negation: after verification, the lattice is semistable exactly when the chain has no nontrivial term. They also permit exact comparison of a specified canonical normalized determinant with a rational squared threshold. For the corresponding quotient \(P\), compare the rational determinant \(\det(\operatorname{Gram}P)\) with the threshold raised to \(\operatorname{rk}_{\mathbb Z}P\). No numerical approximation of a slope is needed for this decision.

## 11. Completed scope and sources

**Theorem 4 (exact construction and verification).** On every written marked lattice of native rank \(k\) and ring degree \(n\), the preceding algorithm returns its exact canonical filtration and a certificate of size (20). Its deterministic verifier runs in polynomial time in its full input and accepts no incorrect filtration. With a Gaussian sampling oracle the algorithm terminates almost surely with the bound (22) and the instance bounds following (21). With the proved quantum sampler, a clocked implementation returns the certified filtration or recognized failure, the latter with probability at most \(1/2\), within \(2^{C\log^2(2M_*)}\beta^C\) steps and qubits. The exponents on the original height are absolute. Every completed output is sound for arbitrary oracle answers of the stipulated lengths.

The algorithm computes the exact canonical filtration despite arbitrarily small original slope gaps. Its ingredients are actual modified lattices, finite shape certificates, exact rational hull arithmetic, the proved two-stage approximation algorithm and the lower-field rank-two tower. Its uncertainty is confined to runtime; verification rules out an incorrect successful output. The proof does not enumerate original short words or assume an unpriced branch containing one.

The same modifications, certificates and algorithm apply directly to any \(E\)-valued \(\mathcal O_N\)-lattice of native rank \(\delta\), with \(N,\delta\) in place of \(n,k\). In that generality the answer is its canonical filtration by \(\mathcal O_N\)-submodules. It need not be the canonical filtration of the underlying ordinary lattice. For example, \(\mathbb Z[\sqrt2]\) with metric \(x^2\) has native rank one and hence no proper native term, while its normalized-trace Gram \(\operatorname{diag}(1,2)\) is not ordinarily semistable. Equality of the two filtrations in the marked input theorem uses the specific isometry-invariance argument of Section 1.

The primary source is [*Quasi-polynomial quantum algorithms for lattices*](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/papers/01-quasi-polynomial-quantum-algorithms.pdf), pinned at commit `487d55985d80f85f6b749248c513ec43eae38336`.

This unit develops primary Section 24 in full through its certificate corollaries, together with Lemma D.5, Theorem A and Corollary 9.9. The source adapter and prime are Lemmas 15.3 and 15.7. The verifier uses the compact rectangular construction of Lemma C.8(b), the exact degree and matrix tests of Appendix C, and the weak-duality certificate theorem of Section 15. The prefix-composition proof is the operative argument of Appendix D.4; the conditional sampler substitution is Section 9.3's summation over reached calls.

The [shape-contraction chapter](SHAPE_ERROR_POTENTIALS_AND_TWO_STAGE_CONTRACTION.md), [two-stage approximation chapter](TWO_STAGE_APPROXIMATION_AND_CANONICAL_POLYGON.md), and [field-tower chapter](RANK_TWO_ORACLES_AND_FIELD_TOWER_INDUCTION.md) supply the completed immediate dependencies. Earlier chapters supply the compact actual flag lattices, Gaussian rounding, integral forms, and sampling interface. No unpublished change to an earlier chapter is required by this proof.

The source development and this exposition received full static readback and independent analytical review. No mathematical program, numerical experiment, test or build was used for this chapter. See the [manuscript contents](README.md) for the distinction between the completed canonical-filtration construction and the separate original-minimum coverage problem.
