# Lower-field lines with recoverable exceptions

At an exact conductor split write \(x=a+\zeta b\) over \(F=\mathbb Q(\zeta^2)\) of degree \(m\). A homogeneous equation for \(a,b\) remains useful if some genuine pairs violate it. The algorithm learns a form from the input, lists the exceptions and searches its roots as original lower-field lines. It also gives a normalized joint trial before a successful shared label is selected.

## Input to the test

Use finitely many trial records and a verifier for genuine ones. The native trials are actual independent child words at fixed grades and raw residues. Write \(u=(b^d,ab^{d-1},\ldots,a^d)\) with \(d\ge1\). The following quantities must be supplied or computed with their costs charged.

- A full \(O_F\)-module \(M\subset F^{d+1}\) containing all genuine \(u\). The integral target section is one choice. The ambient integer module also suffices for integral coordinates. A proper field span already gives an exact cut. [Integral relative sections](RELATIVE_TARGET_FORMS.md)
- Written field-valued functions \(\psi_i\) that vanish on genuine records. For a raw score \(h\) and target \(T\), one can use \((h-T)^j u_\ell\) for \(1\le j\le k\).
- Exact unnormalized sums of pairwise products \(f_i\bar f_j\) for \(f=(u,\psi)\), at the root and on an address prefix. Prefixes must partition the same records counted at the root. Include the cost of ordering and the grade and membership tests. Repeated physical representations count with multiplicity.

For a single additive raw score, the products in this dictionary need score moments through \(2k\). They can be shifted and combined by the binomial formula in polynomial time in \(k\), with bit length \(O(k\log(2+\max |h-T|))\) plus the bits for counts and physical coordinates. Even \(k=\operatorname{poly}(S)\) is affordable in the written input length \(S\) when the digit and grade tables are affordable. Joint monomials in \(a,b,\bar a,\bar b\) up to degree \(2d\) have polynomial count in \(d\). The replay specializes to \(d=1\). Its cost depends on the numerical grades and the chosen small period. For large binary energy caps an affine-bit Gram compilation provides one exact raw equality instead, with its score and prefix costs charged. [Threshold compiler](../code/experiments/gram_target_compile.py)

## Counting and locating the exceptions

For a nonzero coefficient form \(P\), project \(P(u)\) onto the \(F\)-linear span of the nuisance functions \(\psi_i\) using the unnormalized Gram. Denote the residual by \(R\). Retain independent nuisance columns before solving. This field projection minimizes the sum of squared residuals at every embedding and gives a Schur complement on \(d+1\) field coordinates. A nonzero form in its kernel vanishes at every genuine target. In the other cases fix the learned coefficients for all prefixes.

Write \(H_A=\sum_{v\in A} R(v)\overline{R(v)}\) for a set of trial addresses, and put \(\mathfrak b=P(M)\), a nonzero fractional ideal. On a genuine record \(R(v)=P(u(v))\). If this is nonzero, the ideal inclusion \((R(v))\subseteq\mathfrak b\) implies \(|N R(v)|\ge N\mathfrak b\). Hölder over the \(m\) embeddings yields
\[
 \#\{v\in A:v\text{ genuine and }P(u(v))\ne0\}
 \le U(A)=\frac{(N H_A)^{1/m}}{(N\mathfrak b)^{2/m}}.               \tag{1}
\]
Each indicated record contributes at least \((N\mathfrak b)^{2/m}\) to the sum of the geometric means of its squared readings. This sum is at most the geometric mean of the sums. Applying the same inequality to disjoint subintervals gives \(\sum_i U(A_i)\le U(A)\).

Discard any prefix with \(N H_A<(N\mathfrak b)^2\). At every depth at most \(\lfloor U(\mathrm{root})\rfloor\) disjoint prefixes survive. Binary addresses of length \(L\) cost \(O(1+L U(\mathrm{root}))\) prefix tests. For digit addresses multiply by the maximum arity or bisect digit intervals if their prices are available. Verify the surviving singleton records. Every other genuine nonzero pair lies on one of the at most \(d\) lower-field lines found by factoring \(P\). Search the actual line intersections with the inherited predicates. This accounts for the work even on an empty target.

## Acquiring a form and a normalized initial state

Suppose the Schur metric is positive definite. On \(M^\vee=\{c:c(M)\subseteq O_F\}\) give \(c\) the squared norm \(\operatorname{Tr}_{F/\mathbb Q}H_{\rm root}(c)/m\). Its Gram is rational and invariant under the scalar root rotation. Both the dual and the metric can be computed in an integral basis, including when \(M\) is nonfree.

For any competitor \(P\), the rank-one lattice \(\mathfrak b^{-1}P\) belongs to \(M^\vee\). Its squared normalized determinant in this metric is exactly \(U_P(\mathrm{root})\). Indeed scaling \(P\) by a field element scales its fitted residual by that same element. In each embedding its squared weight is therefore \(\sigma H_{\rm root}(P)\). The dyadic power basis in the normalized trace metric has Gram identity; the ideal \(\mathfrak b^{-1}\) contributes covolume \((N\mathfrak b)^{-1}\). No generator of this ideal is needed.

The first vector of the released approximate SIVP algorithm on \(M^\vee\), in rational dimension \(D=m(d+1)\), has squared length at most \((16D)^2\) times the minimum squared normalized determinant. Hence it gives an integral-valued form with \(U(\mathrm{root})\) at most that factor times the infimum over **all** competing field directions. Here \(N\mathfrak b\ge1\) for the returned form, and the arithmetic trace bounds the geometric mean. Only the ring rank \(d+1\) enters this quantum call. The nuisance dimension was eliminated by classical linear algebra. Its cost is quasipolynomial for polylogarithmic \(d\) and affordable input tables. A singular Schur complement instead gives a nonzero exact form by field linear algebra. [Approximate SIVP guarantee, Theorem B(b)](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/PaperDefs/P01/PartTwo.lean#L423)

There is also an exact positive prefix price giving a normalized trial. For \(H=H_{\rm root}\ne0\) use
\[
                  w(A)=m^{-1}\operatorname{Tr}_{F/\mathbb Q}(H_A/H).
\]
These rational weights are additive and \(w(\mathrm{root})=1\). Since every embedding of \(H\) is strictly positive, arithmetic versus geometric means gives \(w(\{v\})\ge 1/U(\mathrm{root})\) at every genuine exception. The conditional prefix weights prepare amplitudes \(\sqrt{w(\{v\})}\) by successive rotations, to any charged accuracy. A verifier and amplitude amplification find an exception, if present, in \(O(\sqrt{\max(1,U)})\) preparations and inverses at constant bounded error. Choose state precision small relative to the promised inverse mass and allocate repetition errors across all calls. For \(d=1\), two \(F\)-independent choices of form have no common nonzero zero. Mixing their two normalized trials with equal probabilities gives mass at least \(1/(2\max_i U_i)\) to each genuine nonzero pair. This requires two directions with nonzero residual. If a form vanishes identically on the trials it already gives an exact line. On a branch with a single affordable direction, (1) still supplies all exceptions and leaves its field line to search.

The same construction applies to the general fixed-rank tower by running on physical coordinate pairs with a nonzero pivot, including the actual original score in every trial. If a word violates any returned form it occurs in that pair's exception search, which must return the **whole** trial record or price its remaining completion. When records are whole physical words, the other words lie in the intersection of the listed pair conditions. This gives at most \(d^{2r-1}\) lines per pivot at parent ring rank \(r\). Charge all pivots, states, prefix costs, child searches and sizes of exception lists at every reached node. Original-coordinate height resets on lines apply as before. A fully covered tower with quasipolynomial bounds on all these quantities takes quasipolynomial total time. A universal bound on the acquisition of affordable trials or on their best residual cost is open.

## A degree-sixteen native check

Take \(n=16,p=97,\omega=19\), and a raw residue period of seven in both children. The replay fits degree-one physical forms, using nuisance readings \((h-T)^j(a,b)\) through \(j=3\). It learns the ordinary positive Gram from the numerical grades and uses Gram LLL on the original native dual. It measures the exact residual cost of the returned row. The finite replay uses the arithmetic trace upper bound for enumerating exceptions and separately checks the embedding-normalized state weights. PARI/GP factors the linear forms, and the small line search checks the original constraints.

At left grade one, right grade two, left residue two and raw target \(-97\), there are 51 initial mixed records. The learned field line contains two genuine words. A third genuine word lies off it. The first fitted form has trace cost strictly between seven and eight; 92 digit-prefix tests find the exception. Two independently directed forms selected from the same reduced basis give a verified initial native mass of about \(0.293248\) on this branch, compared with \(3/51\) for the uniform trial. These are branch-conditioned probabilities. The fields, grades and residues can all be scanned without knowing which branch wins.

With a per-branch trace-cost cap of 64 the scan tested every carry, split and residue at grades one through three. The counts were \(0,0,64\) with no unresolved branch. The exception scan used 3,149 digit-prefix queries across those grades; the maximum admitted trace cost was below 38. Enumeration in the original coordinates verified all 64 shortest words. The finite experiment checks rational state probabilities and the classical readout, without implementing fault-tolerant quantum gates. [Complete replay](../code/experiments/relative_residual_readout.py)

## One prefix test for all field directions

Subtract the nuisance projection from each coordinate of \(u\) to obtain a column \(z(v)\). At every genuine record \(z(v)=u(v)\). Write \(D_0=d+1\) and \(G=\sum_v z(v)z(v)^\dagger\). A singular \(G\) already gives an exact form. For nonsingular \(G\), assign each prefix its leverage
\[
 W(A)=m^{-1}\operatorname{Tr}_{F/\mathbb Q}
    \operatorname{tr}\!\left(G^{-1}\sum_{v\in A}z(v)z(v)^\dagger\right).
\]
These nonnegative rational prices add and \(W(\mathrm{root})=D_0\). Verify every singleton of weight at least \(1/K\) for a positive integer \(K\). At most \(D_0K\) prefixes per depth reach the threshold. Cauchy–Schwarz gives \(z^\dagger G^{-1}z\ge |P(z)|^2/(P G P^\dagger)\) at each embedding. Since \(P G P^\dagger=H_{\rm root}(P)\), integrality and AM–GM imply that every genuine exception to any form with \(U_P\le K\) occurs on this one list. A state with probabilities \(W(\{v\})/D_0\) gives mass at least \(1/(D_0K)\) to each listed record.

Give \(M\) the metric \(q_G(t)=\operatorname{Tr}(t^\dagger G^{-1}t)/m\) with field trace. Each unlisted genuine payload has \(q_G(u)=W(\{v\})<1/K\). Compute the canonical filtration prefix at normalized determinant \(1/\sqrt K\). Projection to the quotient beyond the cutoff rules out any nonzero vector of length below \(1/\sqrt K\). Thus all unlisted genuine payloads lie in the prefix. If its field dimension is \(s<D_0\), its annihilators have at most \(s\) common projective roots. Any \(s+1\le d+1\) distinct directions have independent degree-\(d\) monomial vectors by Vandermonde, including the axis at infinity. For \(s=0\) direct readout covers every nonzero pair.

With largest successive normalized determinant \(\tau\), any \(K>1/\tau^2\) gives a proper prefix. For a full integral native \(M\) of index \(I=[O_F^{D_0}:M]\), a sufficient gate is
\[
                 K>(N\det G/I^2)^{1/(mD_0)}.                         \tag{2}
\]
Indeed the squared normalized determinant in \(q_G\) is \((I^2/N\det G)^{1/(mD_0)}\) and the last slope is at least the overall normalized determinant. A form with \(U_P<K\) also suffices since its ideal-dual line has squared normalized determinant \(U_P\) in the dual metric and bounds the first dual slope. This filtration test removes the approximate SIVP factor. The threshold itself can still be large.

At threshold \(1/8\) the leverage test on the degree-sixteen branch above visited 135 digit prefixes and exposed five records before checking the target. These included all three genuine words. [Exact prefix prices](../code/experiments/relative_residual_readout.py)

## Repeating a preserving cut

Fix an address order, module, nuisance dictionary and budget \(K\). Test all remaining prefixes of leverage at least \(1/K\) with an affordable sound emptiness certificate, such as an incompatible raw-score interval or suffix congruence. If one is certified foreign, delete that whole prefix and refit. Store a disjoint union of excluded address intervals. Prefixes are nested or disjoint, so each current prefix moment costs at most \(O(1+t)\) original queries after \(t\) deletions. The emptiness certificate must apply to the current domain or its original superset.

Let \(G_A\) be the covariance on the newly removed live records using the old fit. The refitted covariance satisfies \(G'\preceq G-G_A\) at each embedding because the old fit remains feasible in every coefficient direction. Either \(G'\) is singular or the inequality \(\log\det(I-D)\le-\operatorname{tr}D\) for \(0\preceq D\prec I\) gives
\[
            m^{-1}\log N\det G' \le m^{-1}\log N\det G-W(A).
\]
While a proper prefix fails, (2) gives \(m^{-1}\log N\det G\ge2\log I/m+D_0\log K\). The number of successful deletions before a terminal cut or exhaustion is at most
\[
  1+K\left[\frac{\log N\det G_{\rm initial}-2\log I}{m}
                            -D_0\log K\right]_+.                       \tag{3}
\]
For fractional \(M\) use squared power-basis covolume in place of \(I^2\). Exact determinant comparisons suffice for decisions. Refitted matrix bit lengths follow from original record bounds and minors. A binary round tests \(O(1+D_0KL)\) prefixes. This charges every renewal in a fixed address tree. A large diffuse collection of foreign records can still leave no certifiably empty heavy prefix and no proper terminal cut.

On the degree-sixteen branch, fix \(K=3\). Initially the threshold exposes two records and neither is genuine. Two certified prefixes remove two and one records. In the first prefix the attainable raw scores have endpoints \(-111,-20\) and stride 91. In the second the only score is \(-111\). Both exclude the target \(-97\). The right side of (2) falls from about 5.573 to 3.527 to 2.240. At this point 48 of the original 51 records remain. The same threshold exposes three records, now all genuine. During the two cuts the search used 88 prefix probes and reached no full word. The final readout used 98 prefix probes. All comparisons and the independent original-branch audit are exact. [Preserving cut and refit replay](../code/experiments/relative_leverage_renewal.py)

### A heavy foreign set from small primes

For an integer discrepancy \(s=h-T\) with \(|s|\le H\), suppose the sole remaining acceptance condition is \(s=0\). Normalize the current leverage distribution by its root mass. Choose \(L_0\ge2\log_2(2+H)/\alpha\) distinct small primes, where \(0<\alpha<1\). Every nonzero \(s\) is divisible by at most \(\log_2 H\) distinct primes when \(H\ge1\). Thus the average probability of passing a prime test is at most the genuine probability plus \(\alpha/2\). Price each surviving leverage mass, for example with an extra small residue counter. If all pass probabilities exceed \(\alpha\), the prepared state has genuine mass greater than \(\alpha/2\). Otherwise retain a congruence passing with probability at most \(\alpha\). This preserves every genuine record and gives \(N\det G'/N\det G\le\alpha^{mD_0}\) after refitting, by trace–determinant AM–GM on the normalized retained covariance across all embeddings. A singular refit gives an exact form.

This alternative holds for the current source. Congruences in different moduli require pricing their conjunction at later rounds. Multiplying their moduli can exceed the quasipolynomial budget even when each new prime is small. The determinant drop does not bound that cost. For padded trees, placeholder events can also serve as known foreign sets, with the price of accumulated exclusions counted explicitly.

### Reusing overlapping tests

There is an input test for exact compression of an entire prime panel. For its \(t\) primes write \(b_i(v)=1_{p_i\mid s(v)}\). Take the vector \(\phi(v)\) of squarefree monomials in these bits through degree \(k\), including 1. Compute
\[
                 C=\sum_v s(v)^2\phi(v)\phi(v)^{\mathsf T}.
\]
Each entry needs the second moment of the raw score with at most \(2k\) prime counters, since repeated indicators are idempotent. Solve \(Cc=0,\ c^{\mathsf T}\phi(\mathbf1)=1\), where \(\phi(\mathbf1)\) denotes the monomials evaluated at the all-ones bit pattern. On every foreign record the sum of squares forces \(c^{\mathsf T}\phi(v)=0\). On every genuine record its value is 1. Thus the same solution prices exact genuine counts and original field moments on **every** physical prefix, using at most \(k\) prime counters per summand. This learns any separator in the written space, with no candidate subset designated in advance. If a foreign record passes every prime, these equations are inconsistent. A product exceeding \(H\) excludes that particular failure.

For instance, if the foreign records attain at most \(k\) distinct values of \(\sum_i b_i\), all different from \(t\), the product of the \(k\) or fewer normalized linear factors at those values is a separator. The linear system discovers it without knowing the values. The same computation can compress an intermediate intersection that still contains foreign trials. In that case replace \(s^2\) by \((t-\sum_i b_i)^2\) to obtain exactly its all-pass indicator. The total cost is \(t^{O(k)}\) times the price of an original moment with at most \(2k\) small moduli, plus polynomial arithmetic in the resulting matrix size and entry bits. There is no input-independent bound here on the required \(k\).

Integer height alone cannot give such a bound, even with extra polynomial dependence on the raw score. In the scalar model use every \(s\in\{0,\ldots,H\}\). Suppose \(k<t\) and there are \(\ell+1\) distinct primes \(r_j\) outside the panel with \(r_j(\max_i p_i)^k\le H\). For every subset \(A\) of size at most \(k\), the foreign scores \(s_j=r_j\prod_{i\in A}p_i\) have bit pattern \(1_A\). A separator of score degree at most \(\ell\) and bit degree at most \(k\) vanishing on those scores must satisfy \(P(0,1_A)=0\), by interpolation in \(s\). Induction in \(|A|\) then kills every multilinear coefficient of \(P(0,\cdot)\) through degree \(k\), contradicting \(P(0,\mathbf1)=1\). Whether a native first-shell trial supplies a cheaper representation depends on which patterns are actually attained.

For a padded source, suppose a record is genuine exactly when none of \(N\) individually priceable placeholder events occurs. If each event has normalized leverage below \(1/(2N)\), the genuine records carry at least half the mass. Otherwise a measurable foreign event can be deleted. For a collection already deleted, let \(J\) count its occurring events. The unweighted root moment \(\sum_v\binom{J(v)}{k+1}=0\) certifies \(J\le k\) on the entire source. Truncated inclusion–exclusion then gives the exact live indicator \(\sum_{i=0}^k(-1)^i\binom Ji\) on every prefix. Charge all joint event moments, including the order-\(k+1\) test. This permits arbitrarily many overlapping deletions when their simultaneous multiplicity stays small.

Exact grades can still leave many physically distinct words in a trial. [Exact-grade control](EXACT_GRADE_RELATIVE_SECTIONS.md) gives a family where separate child sampling and a first-order field section both fail to resolve that multiplicity. [Transverse conductor recursion](TRANSVERSE_CONDUCTOR_RECURSION.md) gives an independent exact search when the coefficient pairs have few departures from a common rational slope along the tower.

### A first-shell panel check

Two finite branches exercise the degree-one separator. In each there are four physical records and one genuine word. Every pair of primes in the chosen panel admits a foreign record, and the learned indicator is the sum of the three divisibility bits minus two.

| Degree, native prime and root | Child grades | Left class | Raw target | Prime panel | Largest period used for fitting | Full joint period |
| --- | --- | --- | --- | --- | --- | --- |
| \(8,1873,1093\) | \(2,7\) | \(3\bmod 57\) | \(0\) | \(2,5,7\) | 1,995 | 3,990 |
| \(16,16481,11479\) | \(2,3\) | \(41\bmod116\) | \(16481\) | \(3,5,7\) | 4,060 | 12,180 |

The replay learns the indicator on each branch, uses it for every prefix, then checks all prefix counts against physical enumeration. Independent unrestricted counts confirm minimum 9 with 16 shortest words in the first lattice and minimum 5 with 32 in the second. The branches and panels were selected by searching for examples where each pair fails. The direct sparse join used less total work on both fixtures. It scanned 596 and 3,614 join entries, compared with 2,106 and 12,145 for the panel algorithm including fitting. These examples establish exact compression of the simultaneous tests and a reduction in the largest required period. [Prime-panel replay](../code/experiments/prime_panel_readout.py)
