# Gaussian dual-row banks and bounded projective first inventories

Alexander Kolpakov — Advent 2026

Analytical note, 11 December 2026. Prepared for local integration; publication remains contingent on release of the operative peer sources. We analyze one possible supplier for the conditional sparse-path search in [Short rational relations between the two halves of an acquired first-word score](../dyadic-single-row/SHORT_RATIONAL_RELATIONS_BETWEEN_THE_TWO_HALVES_OF_AN_ACQUIRED_FIRST_WORD_SCORE.md), SHA256 `6486a73ffdd132e4578d1e8b25f0a919024ce31981b6ab8dda7d45bbf2541f4b`. That source's general acquired rows need not be Gaussian. The conclusions concern fresh sufficiently smoothed rows, small rational combinations, and small rational combinations of their rotations. They are not an obstruction to every Gram-derived chart.

## 1. The actual dual scalar and score

Let \(K=\mathbb Q(\zeta_{2n})\), \(R=\mathbb Z[\zeta_{2n}]\), \(E=\mathbb Q(\zeta_{2n}^2)\), with dyadic \(n\ge2\). Write \(\operatorname{av}=\operatorname{Tr}_{K/\mathbb Q}/n\). An original unary source is a fractional ideal \(I\) with positive invariant metric
\[
 q(x)=\operatorname{av}(\alpha x\bar x),\qquad
 \alpha\in K^+\text{ totally positive}.
\tag{1}
\]
The normalized trace pairing \(\operatorname{av}(ab)\) makes \(R\) self-dual: its power-basis matrix is a signed permutation matrix. Thus the integral ordinary rows on \(I\) are precisely
\[
 l_c(x)=\operatorname{av}(cx),\qquad c\in C:=I^{-1}.
\tag{2}
\]
Integrality on \(I\) also gives integrality on every \(xr\), \(r\in R\), and self-duality implies \(cx\in R\).

The physical dual vector \(y\) corresponds to \(c=\alpha\bar y\), an isometry onto
\[
 (C,q^*),\qquad q^*(c)=\operatorname{av}(\alpha^{-1}c\bar c).
\tag{3}
\]
There is no extra factor of \(n\) in the width or dual norm. The peer's score is exactly
\[
 \sum_{j=0}^{n-1}l_c(\zeta^{-j}x)\zeta^j=cx.
\tag{4}
\]
This follows coefficientwise in the normalized power basis. An integral row gives an integral score, even when the original ideal is fractional or nonprincipal.

## 2. Pointwise residue control and raw rows

For an integer modulus \(a\ge2\), suppose a fresh ideal row has law \(D_{C,s,t}\) and
\[
 \sum_{0\ne v\in C^\#}e^{-\pi s^2\|v\|^2/a^2}\le\delta<1,
 \qquad\kappa=(1+\delta)/(1-\delta).
\tag{5}
\]
The dual and norm refer to (3). Poisson summation bounds any coset numerator above by \(s^n(1+\delta)/(a^n\operatorname{covol}C)\), and its full normalizer below by \(s^n(1-\delta)/\operatorname{covol}C\). Uniformly over the center,
\[
 \Pr[c=u\pmod {aC}]\le\kappa a^{-n}.
\tag{6}
\]
This is a multiplicative pointwise bound, not an additive residue error.

For fixed nonzero \(x\in I\) and an \(E\)-line \(\ell\subset K\), put \(V=x^{-1}\ell\). It is a rational ordinary subspace of dimension \(n/2\). The lattice \(C_V=C\cap V\) has rank \(n/2\) and is saturated in \(C\). Hence its image modulo \(aC\) has exactly \(a^{n/2}\) elements, for every integer \(a\). Therefore
\[
 \Pr[cx\in\ell]\le\kappa a^{-n/2}.
\tag{7}
\]
No first-word primitivity or local unit presentation is needed.

Let \(\mathcal F\) be the original first shell, with \(|\mathcal F|\le3^n\) by disjoint-ball packing. Fix at most \(T\) score-space lines before a bank of at most \(B\) fresh rows. Centers and widths may be adaptive, provided (5) holds conditionally. At \(a=16\),
\[
 \Pr[\text{a raw row captures any first in the line bank}]
 \le\kappa BT(3/4)^n.
\tag{8}
\]
For raw rows alone the line bank can be selected anew before each draw, using earlier data and a uniform bound \(T\). A line selected from the same fresh row must belong to an already counted inventory. Zero rows are included in the upper bound and may be discarded.

More generally, let each member of a fixed rational model bank be an ordinary subspace of dimension at most \(d\). Multiplication by nonzero \(x\) preserves this dimension, and the same saturated-intersection argument gives the raw-row bound
\[
 \kappa BT\,3^n16^{d-n}.
\]
For example, this applies to a source-before-bank catalogue of specified rational tensor tangent or secant spaces; it does not treat a continuously varying tensor-rank variety as a finite catalogue. No half-field stability is needed for this raw-row corollary. When \(d\) and \(\log T\) are polylogarithmic and \(\log B=o(n)\), its exponential decay remains. It makes no assertion about arbitrary deterministic Gram-adaptive changes of ordinary scores.

## 3. Few rational combinations: a composite-modulus proof

For combinations, fix the entire line inventory before the fresh bank. Fix \(x,\ell\), and work in the free quotient \(C/C_V\), of rank \(n/2\). Its conditional residue law has (6), with dimension \(n/2\).

For any fixed selected indices \(i_1<\cdots<i_j\), the joint residue distribution is pointwise at most \(\kappa^j\) times the independent uniform product. The event prescribing the first \(j-1\) selected residues is measurable before draw \(i_j\). Apply the conditional bound given the **entire past**, multiply by that earlier event, and integrate. Iterate. Unselected past draws are marginalized; future unselected draws are never conditioned on.

If a nonzero rational coefficient tuple gives \(\sum b_i c_i\in V\), clear denominators and divide the integer gcd. The resulting primitive tuple has an odd coefficient. Modulo 16 its linear map on independent uniform quotient residues is surjective, since that coefficient is a unit. Its zero probability is exactly \(16^{-n/2}\). There are at most \(16^j\) residue tuples. Offering every subset of at most \(m\) samples gives
\[
 \Pr[\text{some rational combination on at most }m\text{ rows captures a first}]
 \le T(3/4)^n\sum_{j=1}^m\binom Bj(16\kappa)^j.
\tag{9}
\]
This includes zero combinations and rows outside \(C\); rejecting those reduces the event. Arbitrary rational coefficient heights are covered without enumerating integer coefficients. The inventory must precede **all** samples used in a combination. A line chosen from an earlier row in this same bank cannot then be treated as independent of that row.

## 4. Correlated rotations at 101

Assume \(n\ge4\), put \(p=101\), and require (5) at modulus \(p\). Offer every \(\zeta^b c_i\), \(0\le b<n\). Signs and further powers add no directions. The identity \(v_2(101^{2^j}-1)=j+2\) gives orders \(n/2\) modulo \(2n\) and \(n/4\) modulo \(n\), with lower order one at \(n=4\). Thus
\[
 R/pR\simeq\mathbb F_{p^{n/2}}\times\mathbb F_{p^{n/2}},\qquad
 O_E/pO_E\simeq\mathbb F_{p^{n/4}}\times\mathbb F_{p^{n/4}}.
\tag{10}
\]
Each lower prime is inert quadratic in \(K/E\), and all primes are unramified. The case \(n=2\) is the exact planar terminal, not part of this local assertion.

Normalize \(V=x^{-1}\ell=Ew\) relative to the actual fractional ideal \(C\). In completed local fields write \(C_P=\gamma\mathcal O_{K_P}\). Then
\[
 V_P\cap C_P
 =p^{v_P(\gamma)-v_P(w)}\mathcal O_{E_{\mathfrak p}}w.
\tag{11}
\]
The relative coordinate of its displayed generator in \(\gamma\mathcal O_{K_P}\) is a unit. Its reduction is one \(\mathbb F_{p^{n/4}}\)-line in the \(\mathbb F_{p^{n/2}}\)-component. Localization of \(C\cap V\) equals this intersection: express \(V\) by linear equations over \(E\) and use flatness. Ordinary saturation makes its reduction inject into \(C/pC\). Consequently \(C_V/pC_V\) has one such line at each site. Common bad-prime factors of a written generator are removed by (11); neither local primitivity of \(x\) nor global principality is assumed.

Every nonzero \(f\in\mathbb F_p[X]\) of degree less than \(n\) acts invertibly on at least one residue-field component of \(C/pC\). Otherwise \(X^n+1\) would divide \(f\). Its projection modulo \(C_V\) therefore has ordinary rank at least \(n/4\): the full component loses only its half-field line.

Fix \(j\) distinct offered sample/rotation pairs and a nonzero coefficient tuple modulo \(p\). Group it as \(\sum_i f_i(\zeta)c_i\), with \(\deg f_i<n\). Distinct exponents within each sample make its last active \(f_i\) nonzero. Condition only on the past before that last active sample. Its projected map has rank at least \(n/4\), so (6) bounds the required zero quotient residue probability by \(\kappa p^{-n/4}\). Later samples have zero coefficient in this tuple and are not conditioned on.

Any rational combination lying in \(V\) can first be made primitive integral, leaving a nonzero tuple modulo \(p\). Union over at most \(p^j-1\) tuples, every chosen offered subset, all lines, and all firsts gives
\[
 \begin{split}
 &\Pr[\text{some rational combination on at most }m
            \text{ offered rotations captures a first}]\\
 &\qquad\le\kappa T3^n101^{-n/4}
                  \sum_{j=1}^m\binom{nB}{j}(101^j-1).
 \end{split}
\tag{12}
\]
Only one factor \(\kappa\) is used per fixed tuple. The line bank must precede the fresh samples. All correlations between rotations of the same sample remain in this proof. A span of \(m\) signed rotated endpoint differences uses at most \(2m\) offered columns.

Since \(101>3^4\), (12) is exponentially small if \(\log T+m\log(nB)+m\log101=o(n)\). It grants every offered subset, even if processing that entire family would exceed the algorithm's clock. Arbitrary nonlinear sample transformations are not covered.

## 5. The entire sparse-circuit inventory

Fix an integer score budget \(Q\ge1\) before the bank and retain only integral nonzero rows satisfying it. Write \(cx=u+\zeta v\). The fully read peer source proves
\[
 H([u:v])\le\sqrt n\,Q
\tag{13}
\]
and bounds primitive integral coefficients of a rational circuit on at most \(k\ge2\) positions by \((k-1)!H([u:v])^{k-1}\). Its proof uses minimal column dependence, signed minors and absolute projective height, without a principal coordinate ideal.

Take the integer envelope and full inventory
\[
 H'=(k-1)!(nQ)^{k-1},\qquad
 T\le\sum_{j=1}^{\min(k,n)}\binom nj(2H')^j,
 \qquad\log T=O\big(k^2\log(nQk)\big).
\tag{14}
\]
Every nonzero tuple gives \((A,B)\) and \(E(A+\zeta B)\). Axes are included; duplicates lower the count. Every circuit in the peer's promise lies in this **entire fixed inventory**, even if the particular circuit is selected after observing the row or its combination. Equations (8), (9), and (12) apply with this \(T\).

For polynomial \(Q\), fixed \(k\) gives polynomial \(T\), while polylogarithmic \(k\) gives \(\exp(\operatorname{polylog}n)\), still with \(\log T=o(n)\). This is not automatically the strict \(2^{O(\log^2n)}\) clock. Formula (14) is the actual inventory price. No unbounded post-row height selection is included.

## 6. Certified budgets and actual finite-clock rows

If \(U\) is a supplied original incumbent, the exact rational test \(Uq^*(c)\le Q^2\) certifies the score bound on every original word through \(U\), by Cauchy–Schwarz and mark invariance. This applies also to a rational combination after testing its integrality. No first needs to be recognized.

For raw rows a polynomial budget is available in advance. The paid independent-vector routine supplies a nonzero incumbent \(U\le\Phi_n^2\mu(I)\le\Phi_n^2ng\), with specified polynomial factor \(\Phi_n\) and \(g=\operatorname{covol}(I,q)^{2/n}\). The last inequality can be checked by exact determinant powers. The bound \(\mu(I)\le ng\) follows from Minkowski's theorem on an orthonormal cube. For centered dual draws retain \(q^*(c)\le4ns^2\), and set
\[
 Q=\left\lceil\sqrt{4ns^2U}\right\rceil.
\tag{15}
\]
The certified Gaussian has constant probability of passing this norm cap; bounded repetitions and nonzero checks are charged. The upper probability bounds already count every raw draw and permit later exact filtering without conditioning away its cost.

The dual scale is \(g_C=1/g\). For fixed modulus \(a\), unary semistability and reverse Minkowski give the sufficient condition
\[
 s^2/g_C\ge a^2\left(\tau^2+\frac{\log32}{\pi}\right),
 \qquad\tau=10(\lceil\log_2(2n)\rceil+2),
\tag{16}
\]
for (5) with \(\delta=1/64\). The affine-list Fourier supplier permits \(s^2/g_C=O(\log^2(2n)+n/C_0+\log(1/\epsilon))\), with a larger absolute constant, where \(C_0\ge1\) is its available cutoff. Actual conditional samplers within total variation \(\epsilon\) add at most \(B\epsilon\) to each bound, once per raw draw, not once per rotation or combination.

Choose \(\epsilon=2^{-\lceil2K_0n/C_0\rceil}\) for fixed positive rational \(K_0\). If \(n/C_0\,/\log^2(2n)\to\infty\), the narrowed squared width remains \(O(n/C_0)g_C\), (15) is polynomial in \(n\), and \(B\epsilon\) is smaller than every inverse strict-quasipolynomial rate when \(\log B=O(\log^2n)\). Actual center heights, accuracy bits and ideal arithmetic retain the explicit supplier's prices. The constants 16 and 101 are not practical parameter claims.

The root node already bounds this Gaussian attempt to acquire the sparse first-path condition. It does not rule out other independent-vector routines, deliberately non-Gaussian Gram-adaptive charts, unrestricted line inventories, nonlinear operations, or original-query cut progress.

## 7. Operative sources and preservation

The operative score and circuit-height source is [Short rational relations between the two halves of an acquired first-word score](../dyadic-single-row/SHORT_RATIONAL_RELATIONS_BETWEEN_THE_TWO_HALVES_OF_AN_ACQUIRED_FIRST_WORD_SCORE.md), reviewed snapshot SHA256 `6486a73ffdd132e4578d1e8b25f0a919024ce31981b6ab8dda7d45bbf2541f4b`.

The Gaussian source is [Gaussian sampling and approximation from complete affine ideal balls](../dyadic-single-row/GAUSSIAN_SAMPLING_AND_LINEAR_RADIUS_GAIN_FROM_AFFINE_IDEAL_LISTS.md), reviewed snapshot SHA256 `20ac82dc2a4d33acc09b60d8028efa30c9e244254ba63470da9c17be0d982418`, with primary Construction B.1/Proposition B.2. Its quotient extension is [Quotient Gaussians and all successive minima at fixed cyclotomic rank](../dyadic-single-row/QUOTIENT_GAUSSIANS_AND_ALL_SUCCESSIVE_MINIMA_AT_FIXED_CYCLOTOMIC_RANK.md), reviewed snapshot SHA256 `a0168fd7540386f0ae529d9f25a5eb41d0ca28712528313fa76e325972403897`.

The earlier modular-bank note is [Smoothed Gaussian banks and small original spans](SMOOTHED_GAUSSIAN_BANKS_AND_SMALL_ORIGINAL_SPANS.md), reviewed analytical snapshot SHA256 `9384ad4b2af3fcfed6ca26f4ae3e2782f88b4a11f1c7289569d383f09b6c74f0`.

This portable copy preserves the mathematics of the frozen analytical source SHA256 `8dde012d2caaeaa55add5182ce5adad626df43ed55fbd62822e4620631e5c5e3`; only status and source-link text has changed. The original source and exact editorial transformation ledger are preserved separately. All derivations are analytical; no mathematical programs or numerical tests were run.
