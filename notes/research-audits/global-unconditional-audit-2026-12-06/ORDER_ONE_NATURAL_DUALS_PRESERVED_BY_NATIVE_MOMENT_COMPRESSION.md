# Order-one natural duals preserved by native moment compression

Alexander Kolpakov — Advent 2026

Analytical proof note, 11 December 2026. This identifies an exact statistic space in which the priced rational low-rank replacement preserves the whole natural dual objective. It gives a word-or-cut operation at a chosen equally good dual witness. It does not bound the number of subsequent cuts.

## 1. Actual source and the preserved spaces

Let \(K=\mathbb Q(\zeta_{2N})\), \(N\ge2\) dyadic, and let
\[
 x=a_0+B y\in K^r,\qquad y\in\mathbb Z^d,\qquad d=Nr,
 \tag{1}
\]
be a full-span rational affine source. The ordinary rational matrix \(B\) is invertible; no free \(R\)-basis is assumed. The marked original objective \(q\ge0\) is a positive-definite native Hermitian quadratic with any written affine shift. All expectation polynomials below are written in the ACTUAL integer coordinates \(y\).

Define the rational space
\[
 \mathcal S_H=
 \left\{c+L(y)+\operatorname{av}(x^*A x):
 c\in\mathbb Q,\ L\text{ rational affine},\
 A\in\operatorname{Herm}_r(K)\right\}.
 \tag{2}
\]
Here \(\operatorname{av}=\operatorname{Tr}_{K/\mathbb Q}/N\). This fixes every native Hermitian second moment, not every ordinary quadratic moment.

The priced native Hermitian replacement supplies, for every rational normalized PSD first-moment matrix, another such matrix with the same mean, covariance rank at most \(2r\), and identical values on \(\mathcal S_H\). Its full proof and polynomial-bit four-square backend are frozen separately.

There is also a one-reading version. For a written rational affine \(T(y)\), put
\[
               \mathcal S_{H,T}=\mathcal S_H+
                     \{T(y)L_1(y): L_1\text{ rational affine}\}.
 \tag{3}
\]
The separately proved trace-kernel Schur construction preserves this space with rational covariance rank at most \(2r+3\), or \(2r+2\) when the reading variance is zero. It preserves the complete covariance row with \(T\). If \(T\) is integral on the source, (3) contains every unweighted adjacent-integer gap \((T-j)(T-j-1)\), simultaneously for all integers \(j\).

## 2. The natural dual at order one

Use the natural-SOS formulation with physical order \(s=1\). Its radial polynomial is \(A(q)=1+q\), so \(A(q)-A(U)=q-U\). Let \(\mathcal B\) be the written bounded structural set of all non-SOS variables \(b\), including the independent radial multiplier \(\nu\) and predicate multipliers \(\mu_j\). It has the already proved rational strict baseline and finite-bit support oracle. Its objective \(\Phi(b)\) is independent of the moment functional.

The SOS Gram is naturally unbounded and PSD. For a real functional \(\Lambda\) through degree two, write \(w=\Lambda(1)\). The exact natural dual is
\[
 D_U(\Lambda)=
 \begin{cases}
 w+\displaystyle\sup_{b\in\mathcal B}
 \left\{\Phi(b)-\Lambda(\Psi_b)
       +\nu\bigl(\Lambda(q)-Uw\bigr)
       -\sum_j\mu_j\Lambda(h_j)\right\},
                   &M_1(\Lambda)\succeq0,\\[2mm]
 +\infty,           &\text{otherwise}.
 \end{cases}
 \tag{4}
\]
This is the natural cone dual, not the dual obtained by imposing an artificial independent upper bound on the SOS Gram. The public automatic-bound proof supplies the primal bound without changing (4).

Assume that
\[
       q,\ h_j,\ \text{and every }\Psi_b
                     \text{ belong to }\mathcal S_{\mathbb R}:=\mathcal S\otimes_{\mathbb Q}\mathbb R,
       \qquad
       \mathcal S=\mathcal S_H\ \text{or }\mathcal S_{H,T}.
 \tag{5}
\]
For an affine coefficient map \(b\mapsto\Psi_b\), membership is checked on its finitely many RATIONAL coefficient-generator polynomials in \(\mathcal S\) by exact rational linear algebra. Real structural parameters then give polynomials in \(\mathcal S_{\mathbb R}\), not necessarily in the rational space itself. The same finite-span test applies to other written linear parameterizations. No sampling of structural points establishes (5).

Suppose a paid natural-dual computation returns rational \(\Lambda\) with \(w>0\) and \(M_1(\Lambda)\succeq0\). Normalize \(\ell=\Lambda/w\), compute its mean and ordinary covariance, and apply the appropriate replacement. Let \(\ell'\) be the resulting normalized moments and set
\[
                              \Lambda'=w\ell'.
 \tag{6}
\]
Then \(M_1(\Lambda')\succeq0\), \(\Lambda'(1)=w\), and every expectation in (5) is unchanged, by real-linear extension of equality on the rational coefficient generators.

**Exact preservation.** For EVERY \(b\in\mathcal B\), the expression inside braces in (4) has precisely the same value at \(\Lambda\) and \(\Lambda'\). Consequently
\[
                         D_U(\Lambda')=D_U(\Lambda).
 \tag{7}
\]
This preserves the entire support function, including all budgets, hypographs, compatibility equalities and independent cut prices. It is not merely equality at a selected maximizing structural point. The proof does not require evaluating the supremum.

In particular, any certified finite upper bound or near-optimality guarantee for the supplied natural dual remains valid for \(\Lambda'\) against the SAME primal optimum. If the data and predicate family are independent of \(U\), equality holds at every grade \(U\) for the same two functionals. The only cone test at order one is the PSD matrix already preserved.

## 3. A paid original word or a new valid cut

Suppose the original values lie on the known rational grade grid of spacing \(\delta>0\), the queried \(U\) is on that grid, and the natural-dual mass/energy argument gives
\[
                             \ell(q)\le U+\delta/4.
 \tag{8}
\]
The replacement has the same energy. Its exact rational covariance rank \(k\) is at most \(2r\), or \(2r+3\) in (3).

Compute a saturated integer row basis \(P\) of its covariance kernel. If a component of \(P\ell'(y)\) is nonintegral, its adjacent-integer gap is a globally valid quadratic predicate with strictly negative \(\ell'\)-value. Otherwise let \(a=P\ell'(y)\in\mathbb Z^{d-k}\). Saturation gives
\[
                P\mathbb Z^d=\mathbb Z^{d-k},\qquad
                C=\{y\in\mathbb Z^d:Py=a\},
 \tag{9}
\]
an attained affine lattice of ordinary rank \(k\). Acquire its anchor and basis by normal forms and solve exact CVP in the ORIGINAL metric, with the prescribed original zero excluded if necessary. This costs \(2^{O(k)}\) times a fixed polynomial in the written bits. The shifted-target, nonzero-parity-coset rule is used when homogeneous SVP is not applicable.

If its allowed minimum \(\mu_C\le U\), return the verified original words. These are genuine competitors, and are original firsts when \(U\) equals the original minimum. Auxiliary chamber membership is not needed for unconstrained original minimum search. Extra ORIGINAL admissibility constraints need a separately priced constrained solver.

If \(\mu_C>U\), the grade grid gives \(\mu_C\ge U+\delta\). The exact polynomial
\[
      h_C=q-\mu_C+\max(1,\mu_C)\|Py-a\|^2
 \tag{10}
\]
is nonnegative on every allowed original word. On \(C\) this is the defining minimum; outside \(C\) the integral residual has squared norm at least one and \(q\ge0\). Its replacement expectation is at most \(-3\delta/4\). A rank-zero fiber consisting only of the excluded original zero instead uses \(\|Py-a\|^2-1\), with expectation \(-1\). Every case has an exact finite output or recognized failure from the priced acquisition clock.

Thus the input dual can be replaced by an EQUALLY GOOD low-rank natural dual, at which a complete original word-or-cut alternative is available. The negative cut need not be negative at the initial \(\Lambda\); equality (7) is what legitimizes selecting \(\Lambda'\) as the current witness.

## 4. The cut price and its precise limit

For any returned negative cut \(h\), compute the exact rational deficit
\[
             \Delta=-\Lambda'(h)>0,\qquad \widetilde h=h/\Delta.
 \tag{11}
\]
It has polynomial written height, including when the strict deficit is numerically small. Add an independent multiplier \(0\le\mu_{\rm new}\le2\), preserving all old structural bounds. The natural support identity is
\[
               D_{U,\rm new}(\Lambda')
                   =D_{U,\rm old}(\Lambda')+2.
 \tag{12}
\]
Indeed the additional supremum is \(2\max(0,-\Lambda'(\widetilde h))=2\). A strictly feasible old polynomial identity remains strictly feasible after a sufficiently small positive new multiplier: subtract that multiple of an exact coefficient Gram for \(\widetilde h\) from the old strictly positive SOS Gram. The public source gives explicit rational margin bounds for this step. The physical order remains one.

This removes that particular near-optimal witness at a written price. It does not show that the next witness is absent, has smaller rank, or preserves a favorable objective gap. In particular (10) contains ordinary kernel squares, and generally lies outside (2) and (3). Therefore the compression theorem cannot be iterated after arbitrary such cuts without checking the enlarged statistic space again.

The theorem does not promise a bounded sequence of replacements or a universal shortest-word algorithm. It also does not extend to higher-order moments merely because the first-moment matrix can be compressed.

## 5. Complete costs and antecedents

The normalized moment calculations, exact space tests, rational and field Schur operations, saturation and basis inversions have polynomial bit cost and polynomial output heights in \(N,r\), the moment bits, and all written structural data. The real-dyadic four-square compiler is classical Las Vegas polynomial time; exact checks certify every output. Bounded repetitions give recognized failure at most \(\varepsilon\), with an additional factor \(O(\log(1/\varepsilon))\). The original-fiber terminal has cost \(2^{O(r)}\operatorname{poly}(N,r,\beta,\log(1/\varepsilon))\), with a fixed original-height exponent. The preceding acquisition of a natural dual retains its own separately paid optimization cost.

The factorization antecedent is [priced native Hermitian completion](PRICED_RATIONAL_COMPLETION_OF_NATIVE_HERMITIAN_MOMENTS.md), frozen analytical source SHA256 9aeba7e1a66f01d0e1c4cc76377b0291fcecce199c681a65266c7daf98a00ec3. The one-reading extension is [one ordinary reading](ONE_ORDINARY_READING_AND_RATIONAL_HERMITIAN_COVARIANCE_COMPLETION.md), frozen analytical source SHA256 5224a04cabe9a83346c1008a79992e42fa0afa36fa14c41a2e4e7ed4d36ad232. Both use the public real-dyadic four-square compiler a10ee54e.

The natural dual, automatic SOS bound and normalized energy contract are proved in the public [positive dual moments](POSITIVE_DUAL_MOMENTS_FROM_AN_AUTOMATIC_SOS_GRAM_BOUND.md), with frozen analytical antecedent 1cb6f63e. The saturated original fiber, exact shifted/nonzero CVP and priced cut are proved in the public [low-rank dual moments](LOW_RANK_DUAL_MOMENTS_AND_ORIGINAL_FIBER_CUTS.md), with analytical v2 antecedent 1859ad77. The new assertion here is the restricted-space equality (7) and its composition with those complete operations.

No mathematical programs, numerical tests/builds, repository changes or Git writes were used. Proper ordinary source subspaces and additional unrelated statistics are outside the hypotheses.
