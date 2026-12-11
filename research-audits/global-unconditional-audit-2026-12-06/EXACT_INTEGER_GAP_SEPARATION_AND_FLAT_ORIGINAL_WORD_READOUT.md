# Flat dual moments, original words and exact integer-gap cuts

Alexander Kolpakov — Advent 2026

Analytical note, 11 December 2026. This is an exact, paid terminal for a written rational moment functional. It also gives an exact separator for every integer-gap localizer at a fixed polynomial order, without assuming flatness. It does not assert that a bounded certificate optimizer produces these moment data, that they are flat, or that repeated refinements terminate within a prescribed number of steps.

## 1. Actual coordinates and moment input

Write the original affine lattice as \(a+B\mathbb Z^d\), \(d\ge1\), with its exact coordinate inverse and positive rational squared objective
\[
q(z)=q_{\rm orig}(a+Bz).
\tag{1}
\]
Original membership means \(z\in\mathbb Z^d\). An original homogeneous SVP problem additionally excludes the unique coordinate vector, if any, representing the original zero.

In the homogeneous original-norm problem, clear the objective denominators in the actual integer basis by \(D_q\). Every nonzero original word then satisfies the valid quadratic predicate \(q(z)-\delta\ge0\), where \(\delta=1/D_q>0\). Include it among the terminal support tests, so a measure supported only at zero cannot be accepted. For a general shifted objective, use the original-coordinate zero exclusion in (24) instead; a nonzero word of objective zero must not be excluded. A zero-dimensional attained source is checked directly.

Fix a trial grade \(U\), a previously acquired incumbent \(U_{\max}\ge U\), and finitely many written rational predicates \(g_j(z)\ge0\). Their proved validity may be on every original cap word, or on a specified retained subset containing a sought original first. In the latter case the exceptional first words excluded by the predicate construction must already belong to the original candidate pool. A chamber predicate is valid on its retained branch, not on every original word.

For \(t\ge1\), the terminal receives exact rational numbers
\[
y_\alpha=\ell(z^\alpha),\qquad |\alpha|\le2t,\qquad y_0=1.
\tag{2}
\]
Their total written bit size is charged. These are not floating-point estimates or small residuals. Define
\[
M_k(y)_{\alpha,\beta}=y_{\alpha+\beta},
\qquad |\alpha|,|\beta|\le k.
\tag{3}
\]
The flat terminal checks exact Hankel consistency, positivity and
\[
M_t(y)\succeq0,\qquad
R:=\operatorname{rank}M_t(y)=\operatorname{rank}M_{t-1}(y).
\tag{4}
\]
Ranks and positivity are rational linear-algebra questions. Failure of (4) is not a statement of original infeasibility.

The flat-extension theorem says that (4) gives a unique representing measure for these moments, with exactly \(R\) distinct real atoms and positive masses. Its support is the variety of the moment-kernel relations. We use this existence statement from Curto–Fialkow, Theorems 1.1–1.2, and give the extraction and support accounting below. [Primary theorem](https://cs.newpaltz.edu/~fialkowl/files/kmoment.pdf#page=2)

The quotient-algebra and multiplication-matrix method below is also inherited: see Laurent–Rostalski, Theorem 8 and Section 2.2. We give an exact rational implementation and its original-input costs, not a new flat-extension theorem. [The Approach of Moments for Polynomial Equations](https://optimization-online.org/wp-content/uploads/2010/08/2705.pdf)

## 2. Integer readings and actual image membership

Suppose an acquired integral affine score map is
\[
s(z)=b+Tz,\qquad b\in\mathbb Z^p,\quad
T\in\mathbb Z^{p\times d},\quad \operatorname{rank}_{\mathbb Q}T=d.
\tag{5}
\]
Integer endpoints \(L_i\le s_i\le H_i\), together with
\[
(s_i-a)(s_i-a-1)\ge0
\quad(L_i\le a<H_i,\ a\in\mathbb Z),
\tag{6}
\]
force every real score \(s_i\) to be an integer. The bank has \(\sum_i(H_i-L_i)\) quadratics.

This does not by itself force \(z\in\mathbb Z^d\). For example \(T=(2)\) admits \(z=1/2\). The exact additional score-image condition is
\[
s-b\in T\mathbb Z^d.
\tag{7}
\]
It can be tested on an extracted atom by the original inverse and integer normal forms. A claim that the entire real feasible set consists of original words needs (7), a unimodular score chart, or another proved original-integrality condition. We do not assume a small continuous encoding of every possible (7).

Also, scalar inequalities \(\ell(g_j)\ge0\) do not force each represented atom into \(g_j\ge0\). The measure assigning mass \(1/2\) to each of \(-1\) and \(1/2\) is flat at \(t=2\), and has \(\ell(z(z-1))=7/8>0\), although its second atom violates that integer gap. Support needs localizers or explicit atom verification.

The same distinctions apply to an optimizer's dual. Its normalization, PSD condition and budget-multiplier terms must be established from that actual dual.

## 3. Rational multiplication matrices

Choose \(R\) monomials \(\mathcal B=(b_1,\ldots,b_R)\) of degree at most \(t-1\) whose moment columns form a basis, including \(1\). Their Gram
\[
G=(\ell(b_i b_j))_{i,j}
\tag{8}
\]
is rational positive definite. For each original coordinate form
\[
H_j=(\ell(b_i z_j b_k))_{i,k},\qquad X_j=G^{-1}H_j.
\tag{9}
\]
Only moments through degree \(2t-1\) are needed.

Write the measure from (4) as
\[
\ell(p)=\sum_{\nu=1}^R w_\nu p(a_\nu),\qquad w_\nu>0.
\tag{10}
\]
The evaluation matrix \(V_{\nu i}=b_i(a_\nu)\) is invertible, since (8) is positive definite. Hence
\[
G=V^{\mathsf T}\operatorname{diag}(w_\nu)V,\qquad
X_j=V^{-1}\operatorname{diag}(a_{\nu j})V.
\tag{11}
\]
The \(X_j\) commute and are self-adjoint for the \(G\)-inner product. These identities can also be checked exactly. No numerical eigenvalue threshold is used.

## 4. All atoms in one algebraic coordinate

For an integer \(c\ge0\), set
\[
X(c)=X_1+cX_2+\cdots+c^{d-1}X_d.
\tag{12}
\]
For each pair of distinct atoms, equality of their values in (12) is a nonzero polynomial condition in \(c\) of degree at most \(d-1\). There are therefore at most \((d-1)\binom R2\) bad integers. Test \(c=0,\ldots,(d-1)\binom R2\), choosing one whose characteristic polynomial \(\chi_c\) is squarefree. At least one succeeds. All its \(R\) roots are real and distinct. For \(d=1\), use \(X_1\).

Every \(X_j\) is a unique polynomial \(p_j(X(c))\) of degree less than \(R\), found by rational linear algebra. Isolate the roots \(\theta_\nu\) of \(\chi_c\). The complete atom list is
\[
a_\nu=(p_1(\theta_\nu),\ldots,p_d(\theta_\nu)).
\tag{13}
\]
Each atom uses one real algebraic root of degree at most \(R\), not a compositum of independent coordinate roots.

Let \(e\) be the vector of the constant monomial in \(\mathcal B\). Define the polynomial
\[
e_\nu(T)=\frac{\chi_c(T)}
{(T-\theta_\nu)\chi_c'(\theta_\nu)},\qquad
E_\nu=e_\nu(X(c)).
\tag{14}
\]
The numerator is divided as a polynomial; no singular matrix inverse is taken. Then
\[
w_\nu=e^{\mathsf T}G E_\nu e>0.
\tag{15}
\]
These operations occur separately in the simple field specified by \(\theta_\nu\). The masses, their sum and the prescribed moments can be checked exactly.

Let \(W=\binom{d+t}{t}\), and let \(H\) bound the written rational moment and source heights. Rational minor bounds give polynomial bit lengths in \(W,d,H\) for (8)–(12), for \(\chi_c\), and for the polynomials \(p_j\). The chosen \(c\) is polynomially bounded in \(d,R\); the coefficients \(c^{d-1}\) have polynomial bit length.

Exact univariate real-root isolation and algebraic sign determination have polynomial bit cost in these degrees and heights. Rational Sturm calculations, a coefficient root bound and a root-separation bound suffice. The required precision has polynomial bit length. No numerical eigenvalue gap or positive lower mass is supplied for free.

Every original-coordinate floor and integer test is exact. A characteristic-polynomial root bound for \(X_j\) bounds the coordinate magnitude. Algebraic sign tests distinguish equality to a nearby integer from strict inequality, including close cases. All \(R\) atoms and all rejected atoms are charged.

## 5. Sufficient localizers for actual support

For a predicate \(g\) of degree at most \(2a\), define
\[
M_{t-a}(g\,y)_{\alpha,\beta}
 =\ell(z^{\alpha+\beta}g),\qquad |\alpha|,|\beta|\le t-a.
\tag{16}
\]
Let \(a_{\max}=\max(1,\max_j\lceil\deg(g_j)/2\rceil)\), and require \(t\ge a_{\max}\). The tests
\[
\operatorname{rank}M_t=\operatorname{rank}M_{t-a_{\max}},
\qquad
M_{t-\lceil\deg(g_j)/2\rceil}(g_jy)\succeq0
\tag{17}
\]
imply that every atom satisfies every predicate. Indeed choose a full-rank monomial basis of degree at most \(t-a_{\max}\). On that basis the localizer is
\[
V^{\mathsf T}\operatorname{diag}(w_\nu g_j(a_\nu))V.
\tag{18}
\]
Its positivity, invertibility of \(V\) and positivity of the weights give the assertion.

For quadratic or linear predicates, consecutive flatness (4) is sufficient. For higher degrees it is not enough for these truncated localizers: use (17) or test the extracted atoms directly. Equality constraints can be checked on atoms, or by a zero localizer on a full evaluation basis.

The original image condition (7), or simply \(a_\nu\in\mathbb Z^d\), is checked independently. The output consists of all admitted atoms with their actual original objectives. It is not the full set of original cap words.

## 6. A violating atom yields a rational valid cut

Let \(h\) be a rational quadratic proved nonnegative on the retained original target. Suppose \(h(a_\nu)<0\) at a positive atom. On the basis \(\mathcal B\) of Section 3 form
\[
L_h=(\ell(b_i b_jh))_{i,j}.
\tag{19}
\]
All entries are available from (2). By (18), \(L_h\) is not PSD. Exact rational LDL reduction yields a rational vector \(v\) with
\[
v^{\mathsf T}L_hv<0.
\tag{20}
\]
For \(p=\sum_i v_i b_i\), the new predicate
\[
k(z)=p(z)^2h(z)\ge0
\tag{21}
\]
is valid on every retained target word, has degree at most \(2t\), and satisfies
\[
\ell(k)=v^{\mathsf T}L_hv<0.
\tag{22}
\]
This is the interpolation-selector effect obtained by rational linear algebra. No approximation to an atom selector or inverse minimum atom weight is needed. Fraction-free symmetric elimination gives a polynomial-bit witness; a zero diagonal with a nonzero off-diagonal entry is handled by its indefinite two-dimensional block.

If \(a_{\nu j}\) is a nonintegral original coordinate, take
\[
h(z)=(z_j-b)(z_j-b-1),\qquad b=\lfloor a_{\nu j}\rfloor.
\tag{23}
\]
It is nonnegative on all original integer words and negative at that atom. The floor has polynomial bit length even when its numerical magnitude is large. There is no scan of a binary-large coordinate range.

A violated cap, chamber or valid first-only quadratic works in the same way. If the forbidden original zero has coordinate \(z_0\in\mathbb Z^d\), then
\[
h_0(z)=\sum_j(z_j-z_{0j})^2-1
\tag{24}
\]
is valid on every other integer word and negative at \(z_0\). If the original zero lies outside the attained affine source, it cannot survive membership testing.

For \(\deg h=2a>2\), the same construction stays within order \(t\) only when a full evaluation basis lies in degree at most \(t-a\). Otherwise higher moments must be separately acquired. A nonpolynomial rejection also needs its own proved polynomial separator.

Negative-localizer extraction does not itself require flatness. Any available rational \(L_h\not\succeq0\) yields (21)–(22). Flatness guarantees that a violating atom gives such a negative matrix on a full evaluation basis.

## 7. Separating all integer gaps without atom extraction

The construction in this section works for nonflat data as well.

Fix one original coordinate \(x=z_j\), and let \(v\) be the full monomial column through degree \(t-1\), of length \(m=\binom{d+t-1}{t-1}\). Compute the three rational symmetric matrices
\[
A_i=\ell(x^i vv^{\mathsf T}),\qquad i=0,1,2.
\]
For every integer \(a\), its integer-gap localizer is
\[
H(a)=A_2-(2a+1)A_1+(a^2+a)A_0.
\tag{25}
\]
There is an exact algorithm, polynomial in \(m\) and the written matrix heights, which either proves \(H(a)\succeq0\) for every integer \(a\), or produces an integer \(a\) and rational \(w\) with \(w^{\mathsf T}H(a)w<0\). It scans no numerical interval of integers.

Compute the exact bivariate polynomial
\[
\det(I+uH(T))=\sum_{j=0}^m c_j(T)u^j,\qquad
r=\max\{j:c_j\not\equiv0\}.
\tag{25a}
\]
There are \(O(m^2)\) coefficients, since \(\deg c_j\le2j\). Determinant computation by fraction-free polynomial arithmetic, or exact bounded-degree interpolation, has polynomial bit cost and height. For each real \(T\), symmetry gives real eigenvalues and
\(\det(I+uH(T))=\prod_i(1+u\lambda_i(T))\). Its degree in \(u\) equals the rank of \(H(T)\), because the product of its nonzero eigenvalues is nonzero. Consequently \(\operatorname{rank}H(T)\le r\) everywhere and equals \(r\) wherever \(f(T):=c_r(T)\ne0\). For \(r>0\), \(f\) is nonzero and has degree at most \(2r\).

On each connected interval of the real line minus the roots of \(f\), the inertia of \(H(T)\) is constant. The entries are continuous, and a change in the sign of a nonzero eigenvalue would force a rank decrease somewhere on that interval. Hence one integer in each such open interval, when an integer exists, decides positivity for every integer in it. Separately test each integer root of \(f\). There are at most \(2r+1\) intervals and at most \(2r\) root tests. If \(r=0\), the polynomial matrix is identically zero and every test passes.

Exact root isolation, integer-root recognition and algebraic floor/ceiling computations find these test integers. They also handle unbounded intervals and intervals containing no integer. The roots of \(f\), and thus the chosen test integers, have polynomial bit height by the coefficient root bound.

At every test point, exact rational LDL decides PSD and supplies a negative vector if needed. Formula (25a) precludes any untested rank change outside the roots of \(f\). This proves the full oracle.

An equivalent implementation finds a generic-rank principal minor by symmetric elimination over \(\mathbb Q(T)\), using one-dimensional nonzero diagonal pivots or invertible two-dimensional blocks when all current diagonals vanish. Their principal index union gives a nonzero rank-\(r\) minor. Fraction-free minor formulas give the same degree and bit bounds. The characteristic-coefficient method (25a) avoids needing this auxiliary selection.

A failed test gives the valid original predicate
\[
(w^{\mathsf T}v(z))^2(z_j-a)(z_j-a-1)\ge0
\tag{26}
\]
with negative value under \(\ell\). Its degree is at most \(2t\) and its coefficients have polynomial bit length. Run this oracle for each of the \(d\) original coordinates.

If (4) holds and all these oracles pass, every positive atom has integral original coordinates. Otherwise a noninteger atom would violate its adjacent-integer gap, and (18) on a degree-\(\le t-1\) full basis would make that full localizer non-PSD. Thus original integrality of a flat representing measure can be certified without an exponentially long original-coordinate gap bank. Original score-image membership is then automatic, rather than incorrectly inferred from score integrality alone.

For nonflat moments, passing every oracle proves only this family of PSD localizers. It is not a proof of representability or original support.

This is exact separation in moment-coordinate space. There are infinitely many integer indices \(a\) and polynomial square multipliers in the written space, but one polynomial-time oracle either accepts all their nonnegativity conditions or returns the rational expanded coefficients of (26), with a strictly negative pairing against the query and nonnegative value on every original integer word. It does not solve arbitrary thin or zero-dimensional semidefinite feasibility. A rounded known-ball optimization theorem can use this oracle only when its own inner-radius and other hypotheses have been proved.

## 8. The finite candidate-or-refinement operation

For quadratic original conditions, a complete paid operation is:

1. Verify the written moment data and run the all-integer-gap oracles, returning any witnessed valid cut.
2. Test exact flatness. If it fails, report that this extraction terminal did not apply.
3. Extract every positive atom and test all original cap, chamber, zero and objective conditions.
4. Return all admitted original candidates, and return a cut (21) for any atom violating a proved valid quadratic.

If a flat output has no admitted atom, at least one such valid refinement is produced, provided every remaining rejection is represented by a tested quadratic or by the original zero. Mixed outputs can return both candidate words and refinements.

These predicates separate the current functional from the cone of functionals nonnegative on all original-valid inequalities. In a dual with finite upper bounds on primal multipliers, a new predicate may create a priced dual penalty instead of literally excluding the full bounded dual solution. That accounting belongs to the actual bounded optimizer. We do not erase its budget terms.

There are at most \(\binom{d+2t}{2t}\le W^2\) monomials to expand in a new cut. Its height is polynomial, and positive rational rescaling can normalize a coefficient-norm budget while retaining strict negativity. The scale and the exact negative value have polynomial bit length. Adding the predicate to a certificate family still charges its degree, multiplier budget and any updated strict baseline. No bound on the number of repeated refinements is asserted.

## 9. Original competitors versus original minima

An admitted atom through \(U\) is an actual original competitor. If \(U\) is the original first grade, every admitted nonzero atom is a first. If a known original first has positive mass in the represented measure, extraction recovers it. Flatness alone supplies neither condition.

The preceding scalar-metric bisection stores a passing grade at least the original first grade. An arbitrary moment atom through that final grade need not minimize the original objective and cannot replace the scalar/fiber decoder's coverage proof.

Two additional exact certificates suffice:

* A valid lower bound \(\gamma\le\mu\) for the retained original first, together with an admitted candidate of grade \(v\) satisfying
  \[
  v-\gamma<1/D_q,
  \tag{27}
  \]
  where all original objective values lie in \(D_q^{-1}\mathbb Z\), proves \(v=\mu\).
* If a separately certified original-energy moment optimization has value \(\ell(q)=\gamma\), all its extracted atoms are admitted original nonzero words, and a valid lower certificate proves \(\gamma\le\mu\), then every positive atom has objective \(\mu=\gamma\). Its average cannot be below the original minimum.

Pool first exceptions as usual. A certified exclusion below a candidate across the full retained branch portfolio is another way to establish (27). Failure of the flatness test is not such an exclusion. A search using this terminal must keep an unresolved outcome distinct from a proved NO.

The measure can omit other original firsts. Complete atom extraction is not, by itself, complete original minimum-tie enumeration.

## 10. Rank and equation scope

If \(p\in\ker M_t\), then \(\ell(p^2)=0\), so a flat representation makes \(p\) vanish at every represented atom. This is an equation on that measure's support. It is not automatically valid on every retained first or on the entire original cap.

At full column rank, \(M_t\) has no nonzero degree-\(\le t\) kernel polynomial. A measure on sufficiently many original integer points can have positive definite \(M_t\) while omitting every original minimum. This observation concerns those moment conditions, not every possible optimizer or equation mechanism.

Even at full rank, the oracle of Section 7 or another negative localizer can produce a valid inequality. If the available localizers are PSD and the output is nonflat, this note supplies no atoms or new original equation. A singleton of the true discrete feasible set is not a certificate of low-order flatness, and approximate numerical rank is not exact flatness.

## 11. Costs and predecessors

All work after the written rational functional is deterministic classical work polynomial in \(W\), the written predicate bank and the original and moment bit lengths. It includes every integer-gap test, all atoms, rational matrix reductions, characteristic polynomials, univariate algebraic tests, original inverse checks and expanded cuts. No loop enumerates a numerical original-coordinate height or a field compositum.

For \(t=O(\log d)\), \(W=2^{O(\log^2(2d))}\). Quasipolynomial expanded heights and trial counts therefore give a strict quasipolynomial terminal with a fixed original-bit exponent. Moment acquisition, exact rational reconstruction from a numerical output, any added order and the number of refinements are separately charged. Prior quantum preparation of short readings is neither repeated nor erased by this classical terminal.

The repository already contains positive finite-score Hankel extraction in [Affine patch DAGs, Section 3](AFFINE_PATCH_DAG_GLOBALIZATION_AND_ACTUAL_GRADE_TENSOR_EQUATIONS.md), SHA256 941f30d69767799b8b0a8e9c1ab0abd28cc68e2a9610581dab0ebefd2749754e. Its actual positive path measure supplies coverage that an arbitrary dual moment does not.

The independent named-bucket Hankel extraction is in [Signed odd hashes, “An independent moment bound”](../dyadic-single-row/SIGNED_ODD_HASHES_ON_PLANAR_LIFTS.md), SHA256 bbc08b516ee283d4414179b31e9320f2b94566a6a854f7a3b65cb2529771f7aa. Both sources were fully read for this comparison. No novelty claim for flat extraction is made.

[Exact spectral shell pencils](../dyadic-single-row/EXACT_SPECTRAL_SHELL_PENCILS.md), SHA256 10106b70b9ac118e9b5c062f0acb423d2824e9ad77fcc9d6bceaeaa64daeb6bd, was also fully read. It already uses exact inertia and binary-height spectral isolation for actual positive shell transfers. Section 7 here applies a polynomial-matrix inertia partition to all integer-gap localizers of a rational query; it does not import the shell source's actual-word coverage.

The additional operation here composes flat extraction with original-coordinate membership, exact rational negative-localizer cuts and the all-integer-gap oracle of Section 7. It yields original candidates or source-valid refinements under explicit checked conditions. It supplies no universal flatness, minimum-support or bounded-iteration theorem.

For the effect of each valid cut on a bounded dual objective, see [Low-rank dual moments and original fiber cuts](LOW_RANK_DUAL_MOMENTS_AND_ORIGINAL_FIBER_CUTS.md).
