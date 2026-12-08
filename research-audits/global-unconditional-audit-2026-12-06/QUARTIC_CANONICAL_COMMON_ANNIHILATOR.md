# Common reduced support from quartic canonical vanishing

For a unimodular integral marked module of ring rank two, suppose
the middle catalecticant vanishes identically on the first canonical
piece of its fourth invariant power. Then that piece has ring rank
at most two. It is either a projective pure-power line or has a
common squarefree quadratic annihilator over the original field.
The resulting common apolar scheme is reduced and has length at
most two.

The subsequent [endpoint different analysis](QUADRATIC_ENDPOINT_DIFFERENT_BOUND.md)
proves that the vanishing premise is automatic when the first canonical
piece has rank one. Restricting the integral cubic to that projective
line incurs no polarization loss; a nonzero restriction would violate
the canonical slope bound. Rank two still requires the exact vanishing
test. In the free unimodular case, the same continuation also bounds
the discriminant of the acquired quadratic-site order.

The new step is an arithmetic lower bound for the moving-pencil
case, including saturation at ramified dyadic primes. It links
the canonical slope to a common apolar scheme in this quartic
case. A second slope argument excludes a repeated-site jet.
It neither proves that the scheme splits over the original
field nor places an original minimum direction in its support.
There is no corresponding assertion for arbitrary invariant degree.

The root, proof auditor, Socratic peer and as-of auditor completed
full saved-text review, including the dimension and reduced-support
strengthenings, and returned PASS. This is an analytic note: no
mathematical program, source call, experiment, formal build or
historical replay was executed.

## Input, normalization and statement

Let \(K=\mathbb Q(\zeta_{2n})\), with \(n\geq4\) dyadic, and
\(R=\mathcal O_K\). Let \(L\) be an integral marked projective
\(R\)-module of rank two with positive invariant metric and
ordinary normalized-trace Gram determinant one. Global freeness
is not required. All module tensor products here are balanced
over \(R\).

Put \(\Gamma=\Gamma_R^4 L\), the permutation-invariant submodule
of the fourth tensor power, with its inherited metric and single
scalar marking. In a local basis \(e_1,e_2\), write \(E_i\) for
the orbit sum containing \(i\) copies of \(e_2\). Thus

\[
 T=\sum_{i=0}^4 a_iE_i,\qquad
 F_T(X,Y)=\sum_{i=0}^4\binom4i a_iX^{4-i}Y^i,\qquad
 H(T)=
 \begin{pmatrix}
 a_0&a_1&a_2\\ a_1&a_2&a_3\\ a_2&a_3&a_4
 \end{pmatrix}.
 \tag{1}
\]

First prove the following more general small-slope statement.
Let \(S\subset\Gamma\) be saturated of \(R\)-rank two. Assume

\[
 \det H(T)=0\quad\text{for every }T\in S_K,\qquad
 \delta(S)=\operatorname{nd}(S)^2<4.
 \tag{2}
\]

Then the intersection of the quadratic apolar kernels is nonzero:

\[
 \bigcap_{T\in S_K}\ker H(T)\ne0.
 \tag{3}
\]

Consequently one can acquire a nonzero \(K\)-defined homogeneous
quadratic differential operator annihilating every form in \(S_K\).
Its zero scheme is a common apolar scheme of length two, with
repeated points permitted.

For a rank-two first canonical submodule, the determinant identity
in the [canonical catalecticant note](CANONICAL_CATALECTICANT_VANISHING.md)
gives automatically

\[
 \delta(S)\leq\operatorname{nd}(\Gamma)^2
       =\left(\prod_{i=0}^4\binom4i\right)^{1/5}
       =96^{1/5}<4.
 \tag{4}
\]

Thus only the identically singular condition in (2) remains to
be checked for that acquired piece. At this fixed degree it is
an exact four-coefficient test. The present implication does not
use tensor semistability or the Chen--Yuan preprint; those are
separate possible sources of higher-degree vanishing criteria.
After this statement, the dimension bound and the exclusion of
repeated support will give the stronger canonical conclusion in
the opening paragraph.

## Classification of a singular quartic pencil

Work first over any characteristic-zero field \(K\). Take a basis
of the two-dimensional space \(S_K\), with middle matrices \(A,B\).
If \(A,B\) have a common kernel, (3) already holds. Suppose they
do not.

The generic rank of \(A+tB\) is two. It cannot be at most one:
two linearly independent symmetric rank-one matrices have a
rank-two generic linear combination. The middle-matrix map in
(1) is injective, so \(A,B\) are linearly independent.

Choose a primitive polynomial kernel vector
\(v(t)\in K[t]^3\). The nonzero adjugate has rank one, and symmetry
and primitivity give

\[
 \operatorname{adj}(A+tB)=c(t)v(t)v(t)^{\mathsf T},
 \qquad 0\ne c(t)\in K[t].
 \tag{5}
\]

Indeed every adjugate column is a polynomial multiple of \(v\).
Symmetry makes the row of these multiples proportional to \(v\);
Bezout's identity for its primitive coordinates makes the
proportionality factor polynomial. Every adjugate entry has
degree at most two. A nonzero diagonal entry corresponding to
a coordinate of maximal degree in \(v\) therefore shows
\(\deg v\leq1\).

A constant \(v\) would be a common kernel. Hence
\(v(t)=u+tw\), with \(u,w\) linearly independent, and

\[
 Au=0,\qquad Bw=0,\qquad Aw+Bu=0.
 \tag{6}
\]

Symmetry implies that both bilinear forms \(A,B\) vanish on
\(W\times W\), where \(W=\operatorname{span}_K(u,w)\) is a
two-dimensional space of quadratic differential operators.
For example
\(w^{\mathsf T}Aw=-w^{\mathsf T}Bu=0\) and
\(u^{\mathsf T}Bu=-u^{\mathsf T}Aw=0\).

The three quartic operators \(u^2,uw,w^2\) are independent.
A relation between them would make the nonconstant rational
function \(u/w\) algebraic of degree at most two over \(K\),
hence constant, which is impossible. Thus

\[
 S_K=(\operatorname{Sym}^2 W)^\perp.
 \tag{7}
\]

The perpendicular in (7) is the perfect contraction pairing
between degree-four differential operators and invariant tensors.
There is a unique quadratic \(q=aX^2+bXY+cY^2\), up to scalar,
whose apolar hyperplane is \(W\):

\[
 W=\{A_0\xi^2+B_0\xi\eta+C_0\eta^2:
                  2aA_0+bB_0+2cC_0=0\}.
 \tag{8}
\]

Write \(P_q=(\operatorname{Sym}^2 W)^\perp\). If \(q\) is
degenerate, extend scalars and change coordinates to \(q=X^2\).
Then \(P_q=\operatorname{span}(E_0,E_1)\), which has the constant
quadratic annihilator \(\eta^2\). Existence of a constant kernel
descends by field linear algebra. This contradicts the assumption.
Therefore the remaining case is precisely

\[
 S_K=P_q,\qquad b^2-4ac\ne0.
 \tag{9}
\]

This classification is for a two-dimensional quartic pencil;
it is not a classification of larger linear spaces of singular
Hankel matrices.

## An integral cubic Pluecker parametrization

Order the Pluecker coordinates of \(P_q\) as
\((01,02,03,04,12,13,14,23,24,34)\), using the \(E_i\) basis.
A homogeneous representative is

\[
\begin{split}
 p_{01}&=8a^3,&p_{02}&=8a^2b,&p_{03}&=4a(b^2+2ac),\\
 p_{04}&=16abc,&p_{12}&=2ab^2,&p_{13}&=b^3+4abc,\\
 p_{14}&=4c(b^2+2ac),&
 p_{23}&=2b^2c,&p_{24}&=8bc^2,&p_{34}&=8c^3.
\end{split}
 \tag{10}
\]

For example, on \(a=1\), take the wedge of the two vectors

\[
 (4,b,0,-bc,-4c^2),\qquad
 (0,2,2b,b^2+2c,4bc).
 \tag{11}
\]

They annihilate the three products from (8), and their wedge
is (10). Homogeneity gives the formula on \(a\ne0\), and
polynomial continuation gives the other charts. The displayed
vector is nonzero for every nonzero \(q\), so no chart is lost.
For \(q=XY\), it is simply \(E_1\wedge E_3\).

## Primitive local saturation retains a factor sixteen

Let \(\mathcal O\) be a local discrete valuation ring of \(R\),
and use a basis of \(L_{\mathcal O}\). Scale \(q\) so that
\(a,b,c\in\mathcal O\) are primitive. If \(m\) is the minimum
valuation of the ten coordinates in (10), the primitive vector
\(\pi^{-m}p\), up to a unit, generates

\[
 \bigwedge\nolimits^2
     (P_q\cap\Gamma^4 L_{\mathcal O}).
 \tag{12}
\]

This is exactly where saturation is charged: a saturated
submodule of a free module over a DVR is a direct summand, so
its exterior generator is primitive. It is not valid to use
the unsaturated vector (10) without removing its content.

At an odd prime, \(m=0\). If \(a\) or \(c\) is a unit, use
\(p_{01}\) or \(p_{34}\). Otherwise \(b\) is a unit and
\(p_{13}=b^3+4abc\) is a unit.

At a dyadic prime put \(e=v(2)>0\), \(h=v(b)\). If \(h<e\),
the two terms of \(p_{13}\) have different valuations and

\[
 v(p_{13})=3h,\qquad m\leq3h.
 \tag{13}
\]

If \(h\geq e\), primitivity makes \(a\) or \(c\) a unit, so
\(m\leq3e\). The case \(b=0\) is included by taking \(h=+\infty\);
all three coordinates below then vanish. In both cases the
primitive normalized Pluecker vector \(p'\) satisfies

\[
 p'_{04}\in4\mathcal O,\qquad
 p'_{02},p'_{24}\in2\mathcal O.
 \tag{14}
\]

For example, when \(h<e\), their valuations are at least
\(4e+h-3h\geq2e\) and \(3e+h-3h\geq e\).
When \(h\geq e\), subtracting \(m\leq3e\) gives the same bounds.
Extra valuations of \(a,c\) only strengthen them. This argument
allows arbitrary ramification index \(e\).

Let \(\mathcal B\) be the canonical bilinear pairing obtained by
applying the alternating pairing on \(L\) in each of four tensor
slots:

\[
 \mathcal B:\Gamma^4L\otimes\Gamma^4L\longrightarrow
                   (\det_R L)^4,\qquad
 \mathcal B(E_i,E_j)=
       \begin{cases}(-1)^i\binom4i,&i+j=4,\\0,&i+j\ne4.\end{cases}
 \tag{15}
\]

For a decomposable Pluecker vector \(p\), its determinant pairing is

\[
\begin{split}
 Q(p)={}&8p_{01}p_{34}-12p_{02}p_{24}
       +8p_{03}p_{14}-p_{04}^2\\
       &+48p_{12}p_{23}-16p_{13}^2.
\end{split}
 \tag{16}
\]

For the representative (10), direct substitution gives
\(Q(p)=-16(b^2-4ac)^3\), which is nonzero in case (9).
Using the Pluecker relation
\(p_{01}p_{34}-p_{03}p_{14}+p_{04}p_{13}=0\), formula (16) becomes

\[
 Q(p)=16p_{03}p_{14}-8p_{04}p_{13}-p_{04}^2
       -12p_{02}p_{24}+48p_{12}p_{23}-16p_{13}^2.
 \tag{17}
\]

Apply (17) to the primitive normalized vector and use (14).
Every term belongs to \(16\mathcal O\). Equivalently, one can
check directly that
\(v(-16(b^2-4ac)^3)-2m\geq4e\): if \(h<e\), the
discriminant has valuation \(2h\), while if \(h\geq e\) its
valuation is at least \(2e\). At odd primes the required
divisibility is automatic because sixteen is a unit.
Consequently, for the actual saturated module \(S\), the
nonzero determinant pairing has image in

\[
 (\det_R S)^{\otimes2}\longrightarrow
                    16(\det_R L)^8.
 \tag{18}
\]

All constructions are intrinsic under local changes of basis.
Thus (18) glues for projective \(L,S\); neither determinant ideal
needs to be principal.

## Metric bound and exclusion from the first canonical piece

At a complex embedding, equip the determinant line with its
induced Hermitian metric. The alternating pairing of a
two-dimensional Hermitian space has bilinear operator norm one.
Its fourth tensor power, restricted to invariant tensors, also
has norm at most one. For two vectors spanning \(S\), the
determinant of the restricted bilinear pairing therefore obeys

\[
 |\det\mathcal B| \leq \det(\text{Hermitian Gram on }S),
 \tag{19}
\]

with the determinant-line metric on the left. Equivalently,
the map (18), viewed with target \((\det L)^8\), has operator
norm at most one.

Write \(\operatorname{nd}\) for normalized ordinary covolume,
as in the canonical note. A projective rank-two module satisfies
\(\operatorname{nd}(\det S)=\operatorname{nd}(S)^2=\delta(S)\).
Unimodularity gives \(\operatorname{nd}(\det L)=1\).
A nonzero integral image inside \(16(\det L)^8\) has normalized
covolume at least sixteen. Taking the product over embeddings
in (18)--(19), including the coefficient ideals, yields

\[
 \delta(S)^2
 =\operatorname{nd}((\det S)^{\otimes2})
 \geq16,\qquad \delta(S)\geq4.
 \tag{20}
\]

This contradicts (2). Thus the common kernel (3) must exist.
In particular, the standard moving pencil
\(\operatorname{span}(E_1,E_3)\) is excluded not only in an
orthogonal coordinate chart, but in every saturated realization
of that moving-pencil family in the stated unimodular setting.

## Every singular quartic linear space has dimension at most two

Let \(U\subset\Gamma_K^4(K^2)\) be any nonzero linear space on
which the middle determinant vanishes. If every middle matrix
has rank at most one, then \(\dim U=1\), by the same
rank-one symmetric-matrix argument used above.

Otherwise choose a rank-two matrix \(A\). If its kernel is common
to all of \(U\), then \(U\) lies in the kernel of one nonzero
degree-two differential operator. That operator maps binary
quartics surjectively onto binary quadratics: its transpose is
injective multiplication by a nonzero quadratic. Its kernel has
dimension two, proving the assertion in this case.

If the kernel of \(A\) is not common, choose \(B\in U\) with no
common kernel with \(A\). The pencil proof gives the plane \(W\).
After a congruence of the three-dimensional quadratic-operator
space and a change of the pencil parameters, the pencil has form

\[
 tA+sB=
 \begin{pmatrix}0&0&t\\0&0&s\\t&s&0\end{pmatrix}.
 \tag{21}
\]

Indeed the two off-diagonal column vectors are independent;
otherwise the pencil would have a constant kernel. Adding a
vector of \(W\) to the third basis vector then removes both
bottom-right entries.

For any \(C\in U\), expand
\(\det(tA+sB+zC)=0\). Its \(zt^2,zs^2,zst\) coefficients
force respectively \(C_{22}=C_{11}=C_{12}=0\). Thus all
matrices in \(U\) belong to the three-dimensional compression
space of symmetric forms vanishing on \(W\times W\).

The original Hankel space is a hyperplane in the six-dimensional
space of symmetric \(3\)-by-\(3\) matrices. Its annihilating
quadratic has rank three: in the original coordinates the
relation is \(M_{02}-M_{11}=0\). Congruence preserves this rank.
If the entire compression space lay in the Hankel hyperplane,
that annihilator would belong to \(\operatorname{Sym}^2 W\)
and would have rank at most two, a contradiction. Their
intersection therefore has dimension two. We have proved

\[
 \det H|_U\equiv0\quad\Longrightarrow\quad\dim_K U\leq2.
 \tag{22}
\]

This does not assert a common kernel for every such space:
the moving-pencil family above shows why the slope argument
is still needed.

## A canonical first piece cannot have repeated-site support

Now let \(S\) be the actual first canonical submodule of
\(\Gamma^4_R L\), and assume its middle determinant vanishes
identically. Equation (22) makes its rank one or two, and
\(\delta(S)\leq96^{1/5}<4\).

Suppose a common minimal quadratic annihilator is a square.
Its repeated site is an original \(K\)-line \(K\ell\): a
repeated quadratic factor over a characteristic-zero field has
its unique projective root over that field. Put

\[
 C=L\cap K\ell,\qquad a=\operatorname{nd}(C)^2\geq1.
 \tag{23}
\]

The last inequality follows because \(C\), in the inherited
ordinary metric, is an integral lattice with positive integral
Gram determinant. Give \(L/C\) the orthogonal quotient metric;
unimodularity implies
\(\operatorname{nd}(L/C)^2=a^{-1}\).

The saturated repeated-site plane is
\[
 J=\Gamma^4_R L\cap \ell^3 L_K.
\]
Local bases adapted to the primitive line \(C\) show that it
has the exact filtration

\[
 0\longrightarrow C^{\otimes4}\longrightarrow J
 \longrightarrow C^{\otimes3}\otimes(L/C)
 \longrightarrow0.
 \tag{24}
\]

The quotient in (24) has four times its usual squared tensor
metric. This is the orbit-sum factor: after replacing the
second basis vector by its orthogonal projection, the four
tensors containing it in one slot are orthogonal. Consequently
the two line quotients have squared normalized determinants

\[
 a^4,\qquad 4a^2,\qquad
 \delta(J)=\sqrt{a^4\cdot4a^2}=2a^3.
 \tag{25}
\]

This calculation is local on the projective modules and uses the
actual quotient metric, so coefficient ideals and saturation are
retained.

If \(S\) has rank two and repeated-site support, saturation gives
\(S=J\). Semistability of the first canonical piece requires the
subline \(C^{\otimes4}\) to have squared normalized determinant
at least that of \(S\). Thus

\[
 a^4\geq2a^3,\qquad a\geq2,\qquad
 \delta(S)\geq16,
 \tag{26}
\]

contradicting the canonical upper bound.

If \(S\) has rank one and lies in \(J_K\) but is not the pure
line \(K\ell^4\), its projection to the quotient in (24) is
nonzero. It is an integral map of lines with archimedean
operator norm at most one. Its image is a submodule of that
quotient; hence

\[
 \delta(S)\geq4a^2\geq4,
 \tag{27}
\]

again a contradiction.

For a rank-one space, a rank-one middle matrix is a projective
fourth power over \(K\); its direction follows from the Hankel
rank-one relations. Otherwise the middle matrix has rank two
and a unique quadratic apolar kernel. The preceding argument
excludes a repeated quadratic. For rank two, (3) supplies a
common quadratic, and (26) excludes repetition. We obtain the
stronger canonical conclusion:

\[
 \det H|_{S_K}\equiv0
 \ \Longrightarrow\
 \begin{cases}
 S_K=K\ell^4\text{ for some }K\ell,\quad\text{or}\\
 S_K\text{ has a common squarefree quadratic annihilator over }K.
 \end{cases}
 \tag{28}
\]

In the second case the two sites may be quadratic conjugates
over \(K\). Reduced support is not the same as split support.
No source distribution or original-minimum containment is used
or concluded.

## Acquisition, cost and remaining coverage

Given an acquired canonical piece, first check its field rank.
If it exceeds two, (22) says the singularity premise cannot hold.
For rank two, form its matrices \(A,B\); the determinant of
\(A+tB\) has four coefficients, so checking all vanish is exact
field arithmetic. Stack \(A,B\) to acquire the common quadratic.
For rank one, inspect its middle rank to distinguish the
projective pure-power case from the quadratic-kernel case.
Discriminant and repeated-factor tests are exact.

All this costs polynomial time in \(n\) and the written input
bits, with an absolute bit exponent. Saturation, projective
module conversion and exact covolume comparisons use the
existing exact lattice/module arithmetic. The proof does not
require finding the moving parameter \(q\), factoring a
Pluecker invariant or enumerating field extensions.

Acquiring the canonical \(S\) is charged separately to the
published canonical-decomposition interface already used in the
repository. The fourth invariant power has ring rank five, so
this fixed-degree composition stays in that interface's stated
small-rank regime. A failed singularity test gives no conclusion
from this note.

Factoring the common quadratic over \(K\) has polynomial written
cost. A \(K\)-linear factor gives an original direction using
the apolar covector-to-primal convention; an irreducible factor
defines only a quadratic extension scheme. A common scheme is
not necessarily split. If an original power \(x^4\) actually
belongs to \(S_K\), every common annihilator vanishes at its
direction, but this theorem does not establish that containment.
The [Wronskian direction readout](BINARY_WRONSKIAN_DIRECTION_READOUT.md)
also preserves sufficiently deep jet intersections, with its
separate coverage condition.

Thus the result supplies common reduced support from canonical
vanishing in degree four. It is not an exact-SVP theorem, not a
first-canonical-rank bound without the vanishing premise, and
not a minimum-site capture theorem. Higher-degree moving-support
spaces and original minimum capture remain separate obligations.

For FREE unimodular inputs, the subsequent
[quadratic-site transfer](QUADRATIC_SITE_MINIMUM_TRANSFER.md) uses the
antiunitary symmetry to make the pair orthogonal. In the nonsplit case
it identifies the ENTIRE original lattice and metric with a unary
lattice over a computed CM order. An exact minimum there decodes to
an original minimum without site containment. Optimization on that
new order remains unpriced; the transfer has this additional scope.

## Prior work and review boundary

Singular pencils, apolarity and binary-pencil invariants are
classical. C. T. C. Wall's
[Pencils of binary quartics, 1998](https://www.numdam.org/item/RSMUP_1998__99__197_0/)
classifies quartic pencils and studies their invariant ring;
the relevant primary sections were inspected. The elementary
adjugate proof above is included to avoid importing a
classification convention or an untracked integral normalization.

The repository's [Hessian/apolar readout](HESSIAN_AND_APOLAR_TENSOR_READOUT.md)
already acquires and factors low-degree annihilators of supplied
rows and common jet banks. The
[canonical catalecticant note](CANONICAL_CATALECTICANT_VANISHING.md)
already supplies the determinant formula and a vanishing gate.
The [Wronskian note](BINARY_WRONSKIAN_DIRECTION_READOUT.md)
already distinguishes moving row sites from common support.
The addition here is the explicit primitive local divisibility
in (14)--(18), its slope exclusion (20), and the repeated-jet
exclusion (24)--(27). Together with (22), these convert quartic
canonical vanishing into common reduced support.

Full saved-text reviews by the root, proof auditor, Socratic peer
and as-of auditor are complete with PASS, including (21)--(28).
Only this new analytic file was edited. No mathematical execution,
source call, experiment or historical replay accompanied it.
