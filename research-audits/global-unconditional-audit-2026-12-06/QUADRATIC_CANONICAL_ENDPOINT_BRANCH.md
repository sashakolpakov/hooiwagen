# A quadratic canonical branch with a bounded endpoint order

For every integral unimodular projective binary dyadic module,
the first canonical piece of the invariant tensor square has rank
two or three; rank one is impossible. If it has rank two, its
orthogonal complement acquires a reduced orthogonal pair of
directions, and hence an exact quadratic CM-order presentation of
the entire original lattice. No vanishing test on a quartic bank
is needed for this branch.

The actual multiplier-order discriminant satisfies
\[
                 D\leq2^{2n/3}.
\]
This is stronger than the rank-two quartic endpoint bound; the
rank-one quartic estimate remains smaller. It does not solve exact
optimization over that order. The full-rank-three
first piece is the semistable case and is not handled by this
branch. Thus this is a computable structural alternative, not a
global exact-SVP theorem.

The root, proof auditor, Socratic peer and as-of auditor completed
full saved-text review and returned PASS. No mathematical program,
source call, experiment, build or replay was executed.

## Input and the determinant-line real structure

Let \(K=\mathbb Q(\zeta_{2n})\), \(n\geq4\) dyadic,
\(R=\mathcal O_K\), and \(F=K^+\). Let \(L\) be a projective
rank-two \(R\)-module with positive integral invariant metric,
ordinary Gram determinant one, and Hermitian form \(H\), with
\[
            q(x)=\operatorname{av}_K H(x,x).
\]
The module need not be free, and no free basis is sought. Write
\(\mathcal D=\det_R L\) with its induced Hermitian metric.
It is an invertible metrized line of normalized determinant one.

The
[determinant-twisted real structure](DETERMINANT_TWISTED_CANONICAL_REAL_STRUCTURE.md)
gives a natural integral conjugate-linear isometry
\[
       T:L\longrightarrow L\otimes_R\overline{\mathcal D}.
 \tag{1}
\]
Wedge duality and the selfdual Hermitian pairing construct (1);
unimodular determinant duality also identifies
\(\overline{\mathcal D}\) with \(\mathcal D^{-1}\).
Twisting by this degree-zero line preserves all slopes and the
canonical filtration. The reason does not require a general
tensor-semistability theorem: every \(K\)-submodule determinant
is multiplied by the corresponding power of the line determinant,
and canonical pieces are \(K\)-linear by uniqueness under the
isometric scalar marking.

Choose a rational determinant frame of squared norm \(d\in F_{>0}\).
The resulting fixed-chart map \(T_0\) satisfies
\[
 T_0^2=-d^{-1},\qquad
 H(T_0x,T_0x)=d^{-1}H(x,x),\qquad H(x,T_0x)=0.
 \tag{2}
\]
On the invariant square
\(\Gamma_R^2L=(L\otimes_RL)^{\mathfrak S_2}\), put
\[
                  U_2=d\,\Gamma^2(T_0).
 \tag{3}
\]
This is a rational conjugate-linear antiunitary involution.
It preserves the rational space of every canonical piece.
Neither \(T_0\) nor \(U_2\) is asserted to preserve the original
integral lattice in this rational trivialization. Their global
integral meaning is the line-valued map (1).

## The real quadratic determinant identity

Use the invariant orbit-sum convention
\[
 t=a\,e_1^2+b(e_1\otimes e_2+e_2\otimes e_1)+c\,e_2^2,
 \qquad F_t(X,Y)=aX^2+2bXY+cY^2.
 \tag{4}
\]
Its determinant is the coefficient-integral quadratic law
\[
       P(t)=ac-b^2\in\mathcal D^2.
 \tag{5}
\]
This law and its target line glue over every local projective
basis. In an orthonormal complex chart the tensor norm is
\(|a|^2+2|b|^2+|c|^2\), and \(U_2\) acts as
\[
                (a,b,c)\longmapsto(\bar c,-\bar b,\bar a).
\]
Consequently a nonzero fixed tensor obeys
\[
 c=\bar a,\quad b=-\bar b,\qquad
       P(t)=|a|^2+|b|^2=\tfrac12\|t\|^2>0.
 \tag{6}
\]
In arbitrary input coordinates the invariant statement is
\(\|P(t)\|_{\mathcal D^2}=\|t\|^2/2\). The orthonormal chart
is used for the proof only; no algebraic square root of the
input metric is required by the algorithm.

## Rank one is impossible for the first canonical piece

Let \(S\) be the first canonical submodule of \(\Gamma_R^2L\).
In any projective pseudo-basis the invariant square has binomial
metric weights \(1,2,1\). Its determinant-line factors are the
appropriate powers of \(\det L\), whose normalized determinant
is one. Therefore
\[
 \operatorname{nd}(\Gamma_R^2L)^2=2^{1/3},\qquad
                    \delta(S):=\operatorname{nd}(S)^2\leq2^{1/3}.
 \tag{7}
\]
Suppose \(S\) has \(R\)-rank one. Its rational line is
\(U_2\)-stable. If \(U_2(t)=\lambda t\), then
\(\lambda\bar\lambda=1\); multiplying by \(1+\lambda\), or
by \(i\) when \(\lambda=-1\), supplies a nonzero fixed rational
generator. This is an explicit Hilbert-90 step, not a unit search.

By (6), \(P\) is nonzero on this line. Restriction of (5) is an
integral linear map of projective lines
\[
                    S^{\otimes2}\longrightarrow\mathcal D^2.
 \tag{8}
\]
There is no polarization denominator in (8): the quadratic
coefficient on a one-dimensional local basis is integral. At
every embedding its operator norm is exactly \(1/2\), because
every complex multiple of the fixed generator satisfies (6) in
absolute value. The target line has normalized determinant one,
and the nonzero integral image has normalized determinant at
least one. Hence
\[
       1\leq\tfrac12\operatorname{nd}(S^{\otimes2})
          =\tfrac12\operatorname{nd}(S)^2,
       \qquad\delta(S)\geq2,
 \tag{9}
\]
contradicting (7). Thus the first canonical rank is two or three.

## Rank two acquires an orthogonal endpoint pair

Suppose now \(\operatorname{rank}_R S=2\). Compute its Hermitian
orthogonal complement
\[
                  G=S_K^\perp\subset\Gamma_K^2(L_K).
 \tag{10}
\]
This is a rational \(K\)-line, acquired by exact field linear
algebra. Antiunitarity makes it \(U_2\)-stable. The preceding
Hilbert-90 step gives a nonzero fixed generator \(g\).
Equation (6) implies \(P(g)\ne0\), so its binary symbol has
two distinct linear factors over a quadratic etale extension.

The coefficient vectors of those factors are the two **primal**
directions in \(L_K\) after extension. The projective action of
\(T_0\) preserves the unordered pair, since \(U_2g=g\) differs
from \(\Gamma^2(T_0)g\) only by a scalar. It has no fixed
complex line: \(T_0x=\lambda x\) would give
\(-d^{-1}x=|\lambda|^2x\). Thus it exchanges the two directions,
and (2) says they are orthogonal at every embedding.

In an orthogonal site basis \(u,v\), the tensor \(g\) is a
nonzero multiple of the mixed orbit tensor
\(u\otimes v+v\otimes u\). Its orthogonal complement is exactly
\[
                         S_K=K\text{-descent of }\langle u^2,v^2\rangle.
 \tag{11}
\]
Since the canonical piece is saturated, \(S\) is the actual
saturated endpoint-square bank in \(\Gamma_R^2L\). No separate
capture of an original minimum in either site is asserted or
needed for the whole-lattice transfer below.

### Primal factors are not polynomial zero vectors

If the acquired tensor symbol is
\(F_g(X,Y)=aX^2+2bXY+cY^2\), taking the coefficient vectors of
its linear factors gives the directions in (11). If instead one
uses a polynomial whose projective **zeros** are those directions,
the correct equation is
\[
       Q_g(X,Y)=F_g(-Y,X)=cX^2-2bXY+aY^2.
 \tag{12}
\]
Using the zeros of \(F_g\) itself without this conversion would
confuse covectors with the required primal directions.

An explicit constructor avoiding root selection is
\[
       M=\begin{pmatrix}b&-a\\c&-b\end{pmatrix},
       \quad M^2=(b^2-ac)I,\quad
       \det[x,Mx]=Q_g(x).
 \tag{13}
\]
Because \(P(g)\ne0\), the algebra \(E=K[M]\) is quadratic
etale. Its eigenspaces are precisely (11)'s primal sites.
Orthogonality makes it stable under the Hermitian adjoint, with
the positive involution required for a CM field, or the split
CM algebra \(K\times K\).

## The actual order and the stronger discriminant bound

Use the exact
[quadratic-site construction](QUADRATIC_SITE_MINIMUM_TRANSFER.md),
with its projective extension supplied by the determinant twist.
It acquires
\[
 O=E\cap\operatorname{End}_{\mathbb Z}(L),\qquad
 I=\phi^{-1}(L),\qquad
 H(\phi x,\phi y)=\operatorname{Tr}_{E/K}(\beta xy^\dagger).
 \tag{14}
\]
Here \(\phi:E\to L_K\) is a cyclic identification, \(I\) is
invertible over its actual quadratic multiplier order, and
\(\beta\) is totally positive. The original lattice, metric,
ordinary dimension and all vector fibers are retained. There is
no maximal-order saturation or implicit replacement of the
original ideal.

Let \(\mathfrak D\) be the relative different of \(O/R\), and
let \(D=N_{K/\mathbb Q}\operatorname{disc}(O/R)\). The
[saturated endpoint formula](QUADRATIC_ENDPOINT_DIFFERENT_BOUND.md)
applies without freeness:
\[
        J_k=I^k\mathfrak D^{k-1},\qquad
                   \det G_{J_k}=D^{k-1}.
 \tag{15}
\]
By (11), the present canonical \(S\) is exactly \(J_2\), of
ordinary dimension \(2n\). Combining (7) and (15) gives
\[
    \boxed{\quad D^{1/(2n)}\leq2^{1/3},\qquad
                        D^3\leq2^{2n}.\quad}
 \tag{16}
\]
The integer comparison in (16) avoids numerical root tests.
The order and field consequences in the endpoint note apply
with this stronger bound: the next dyadic field and genuinely
new rational quadratic composita cannot be the nonsplit site
field; the order is maximal and unramified above three; and a
nonsplit field must ramify at some odd prime other than three.
The last assertion uses the previously cited dyadic class and
unit-signature facts. None of these exclusions enumerates the
remaining fields or solves their ideals' minima.

## Acquisition cost and the unresolved branch

The invariant square is acquired on the actual projective
module by the existing fixed-degree tensor supplier. Its field
rank is three. The existing canonical-filtration algorithm,
with its stated source-failure conventions, obtains \(S\) in
\(\operatorname{QP}(n)\operatorname{poly}(\beta_{\rm in})\) time.
After that call, every operation above is polynomial in the
written input: fixed-degree tensor and determinant arithmetic,
the Hermitian orthogonal-complement solve, explicit Hilbert 90,
(13), a cyclic vector, multiplier-order preimages and HNF, and
the trace-pairing solve for (14). No free generator of
\(\det L\), norm-one search on that line, or large residue-field
enumeration is required. The original-bit exponent is fixed.

If the first rank is three, \(\Gamma_R^2L\) is semistable and
this branch returns no distinguished endpoint order. If the
rank is two, it returns the exact representation (14) and
bound (16). This branch is acquired from the input; it is not
a promise of an unknown site supplied by the user. It still
does not price exact minimum selection in \(I\). In particular,
the [trace-profile codifferent menu](TRACE_PROFILE_CODIFFERENT_MENU.md)
remains exponential under the stronger discriminant bound.
The higher-degree canonical branches remain available for the
semistable-square case, with their separately stated scopes.

## Prior credit and review

The invariant-tensor metric, canonical-filtration supplier and
degree-zero line twisting are prior ingredients. Existing
[binary-form descent](../../BINARY_FORM_DESCENT.md) uses canonical
pieces to acquire vanishing relations under a shortness bound,
and [semistable frame splitting](../../SEMISTABLE_FRAME_SPLITTING.md)
uses canonical spaces and tensor decoding under a hidden-frame
index bound. Neither supplied the particular automatic
rank-one exclusion and complementary quadratic endpoint branch
proved here in the limited source review for this note.

The added composition is the degree-two real determinant identity,
the actual orthogonal-complement acquisition with the correct
primal-factor convention, and its application of the exact
different formula to obtain (16). It neither asserts universal
instability of the square nor a uniform exact-SVP optimizer.

The root, proof auditor, Socratic peer and as-of auditor completed
full saved-text review and returned PASS. Only this new analytic
note was edited, and no mathematical execution or historical
replay occurred.
