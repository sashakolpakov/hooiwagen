# Field-valued PSD-face closure and an acquired interior moment

Analytical source, 8 December 2026. No mathematical program, experiment,
verifier, build, import or replay is run. Author, root, Socratic peer and
as-of/results full saved-copy reviews through (12), Sections 1-9: PASS.
Mathematical source frozen after the four full reviews; no previously
frozen source or publication checkout is changed by this note.

The rational PSD-face processor extends to Hermitian relations valued
in a totally real field. Sampling at one real place uses one additional
primitive-element variable. Descent returns to the original CM field
after each step, and the FIELD dimension of the relation span drops.
Thus t field-valued relations require at most t successful reductions,
rather than first expanding to approximately nt rational relations.
The operation acquires the minimal field-rational moment support and
a totally positive-definite moment on that support. It does not acquire
the initial certified relations or an integral point at a prescribed cap.

## 1. Exact input and output

Let F be an explicitly presented totally real field of degree f, and
let K=F(i), with conjugation fixing F and sending i to -i. Put n=2f.
This includes the dyadic cyclotomic fields of degree n>=2. Write
F=Q(alpha), with alpha an integral primitive element and its monic
irreducible polynomial supplied. Real-root isolation acquires its f
real embeddings. All field-description and coefficient bit lengths
are charged to the original written height H_0.

Supply Hermitian M-by-M matrices C_1,...,C_t over K, M>=1. Using real
diagonal and real/imaginary off-diagonal coordinates, linear algebra
over F replaces the list by a basis of its F-span. Let t denote that
dimension. The equations are FIELD-VALUED:

    Tr(C_j X)=0 in F,     1<=j<=t.                       (1)

They are not merely equations after applying Tr_(F/Q). Define

    M_K={X in Herm_M(K): sigma(X)>=0 at every real place sigma of F,
                          Tr(C_j X)=0 in F for all j},
    U_* = sum_(X in M_K) im_K(X).                        (2)

At a real place, extend sigma to K by sending i to the usual complex i.
The other extension conjugates the Hermitian matrix and has the same
PSD condition. Every K-vector b satisfying b* C_j b=0 in F has bb* in
M_K.

The algorithm acquires a K-basis R_* of U_* and a moment X_* in M_K
whose K-range is exactly U_*. If U_*=0, take X_*=0. Otherwise it
acquires a totally positive-definite Hermitian T_* over K with
X_*=R_* T_* R_*^*. The bit cost and output-height bound are

    (nM+1)^{O((t+2)^3)} poly(H_0),                       (3)

with an absolute exponent on the original bit length. The support is
the smallest K-rational support face containing the moments in (2).
It is not asserted to equal the support of arbitrary independently
chosen real-place moments, or the span of the K-rational rank-one
solutions. The acquired moment need not be integral or satisfy an
original energy cap.

The field-equation premise matters. For F=Q(sqrt(2)), C=(sqrt(2)) and
X=(1), the averaged trace of CX is zero but its field trace is sqrt(2).
A chosen-place positive stress would exclude X. An averaged-only
equation is therefore not an admissible input to this processor.

## 2. A chosen-place stress in t+1 real variables

Maintain a full-column K-matrix R spanning the current subspace U,
initially R=I. Acquire an F-basis D_1,...,D_q of

    span_F{R* C_j R},       q<=t.

If U=0 or q=0, stop. For each real embedding sigma of F, test whether
real y_1,...,y_q exist with

    D_sigma(y)=sum_j y_j sigma(D_j)>=0,
    Tr D_sigma(y)=1.                                    (4)

Stop at the first success. If all f places decline, terminate the
closure. Every failed test is charged.

Write D_j=A_j+iB_j, with A_j symmetric and B_j skew-symmetric over F.
Compute the coefficients of det(zI+sum y_j D_j) over F[y]. Hermitian
symmetry puts them in F[y]. Reduce their coefficients in alpha modulo
its defining polynomial. For m=dim_K U, the y-degrees are at most m
and the alpha-degrees are less than f.

Introduce ONE real variable a for sigma(alpha), impose its defining
polynomial and a rational isolating interval selecting sigma, and
impose nonnegativity of all characteristic coefficients plus trace one.
For a Hermitian matrix these coefficient conditions are equivalent to
PSD: a negative eigenvalue would give a positive root of det(zI+D),
impossible for a monic polynomial with nonnegative coefficients.

This is a rational semialgebraic system in q+1<=t+1 real variables,
with O(M) conditions and degree O(nM). Clear rational denominators
by positive integers. Exact coefficient construction costs at most
(nM+1)^{O(t+1)} operations by interpolation or division-free determinant
arithmetic. There is no variable for each rational coordinate of each
y_j.

Exact real-algebraic sampling acquires a joint real sample including
a and the y_j. We use the conservative sample-height bound in
[Basu, Theorem 3.6 and the following component-sampling statement](https://www.math.purdue.edu/~sbasu/raag_survey2011.pdf#page=18).
The characteristic-coefficient method and algebraic sample operation
are credited to the existing
[positive-relation processor](POSITIVE_RELATION_COEFFICIENT_DESCENT.md).

## 3. Relative coefficient descent back to K

Let E be the joint REAL number field of a successful sample. It contains
a=sigma(alpha), hence the selected copy sigma(F). Retaining a in the
sample is important; it is not adjoined through a later uncontrolled
extension. Since E is real and sigma(K)=sigma(F)(i),

    E intersect sigma(K)=sigma(F).

The extension sigma(K)/sigma(F) is quadratic. A basis of E over
sigma(F) therefore remains linearly independent over sigma(K).
Choose a relative basis e_0,...,e_(d-1) and expand

    D_sigma(y)=sum_(b=0)^(d-1) e_b sigma(B_b),
    B_b in Herm_m(K).                                  (5)

The reality of the e_b and uniqueness of expansion preserve Hermitian
symmetry. Replace the selected copy sigma(alpha) by the original alpha
when writing these matrices in the original K-presentation.

The conversion is elementary rational linear algebra. Obtain an
irreducible joint presentation E=Q(eta), of degree Delta, and write
sigma(alpha) as a rational polynomial in eta. If a sampled univariate
polynomial is reducible, rational factorization and the selected real
root choose its irreducible component, with polynomial written cost.
Let d=Delta/f. Because E=sigma(F)(eta), the powers eta^b for 0<=b<d
are a relative basis. Consequently

    {sigma(alpha)^a eta^b: 0<=a<f, 0<=b<d}

is a Q-basis of E. Form and invert its Delta-by-Delta rational coordinate
matrix in the eta power basis. Solving in it groups each stress entry
into coefficients in sigma(F), giving (5). No factorization over F or
K, and no new relative primitive-element search, is needed.

Acquire by K-linear algebra

    W=intersection_b ker_K(B_b)
      ={v in K^m: D_sigma(y) sigma(v)=0}.                (6)

Choose a K-basis Q of W and replace R by RQ. Discard E after this
coefficient descent. Every new round starts over the original K;
sample fields from different rounds are never joined.

## 4. Preservation and at most t successful reductions

Suppose X belongs to (2) and its range lies in the current U. A K-linear
left inverse of R writes X=R X_U R*, with X_U Hermitian over K and
totally PSD. Its FIELD traces against the D_j are zero. At the selected
place,

    Tr(D_sigma(y) sigma(X_U))=0.

Both matrices are PSD, so their product is zero. Indeed conjugating
one by the positive square root of the other gives a PSD matrix of
zero trace. Each column of X_U belongs to K^m, so coefficient
independence in (5) puts it in (6). Every moment in (2), and every
certified original feature vector, is preserved.

The nonzero sampled stress becomes zero after restriction to W.
The F-linear restriction map on the q-dimensional relation span thus
has nonzero kernel after extending scalars to E through sigma. Its
rank is unchanged by field extension, so its F-rank drops too:

    q_next<=q-1.                                       (7)

There are at most t successful reductions, independently of n and of
the ordinary feature dimension. Every successful step also strictly
reduces dim_K U. The stress coefficients need not belong to F.

## 5. Terminal support and local interior moments

Suppose the terminal U is nonzero, of dimension m. At each real place
sigma the restricted relation span has no nonzero PSD member; otherwise
(4) would succeed. The semidefinite alternative supplies a positive-
definite Hermitian matrix in its trace annihilator. For an elementary
proof, project the compact convex set of PSD trace-one matrices onto
the orthogonal complement of the relation span. Its image excludes
zero; strict separation gives a positive-definite member of that
orthogonal complement.

A local positive-definite trace-one moment can itself be ACQUIRED in
q parameters. Maximize log(det T) on the slice

    T>0,       Tr T=1,       Tr(sigma(D_j)T)=0.

This slice has a positive-definite point, and its PSD closure is compact.
The maximum is interior because log(det) tends to minus infinity at
the singular boundary. The identity matrix is independent of the
relation span, since the latter contains no nonzero PSD matrix.
The multiplier equations give T^(-1)=aI+sum lambda_j sigma(D_j).
Taking its trace after multiplication by T gives a=m. Hence it is
enough to acquire real y satisfying

    Y=I+sum_j y_j sigma(D_j)>0,
    Tr(sigma(D_j) adj(Y))=0 for all j,
    T_sigma=Y^(-1)/m.                                 (8)

Conversely, every solution of (8) yields a positive-definite annihilating
moment. The identity Tr(YY^(-1))=m and the annihilating equations give
Tr(Y^(-1))=m, so Tr(T_sigma)=1. Positive definiteness is expressed by
the characteristic-coefficient conditions plus det(Y)>0. The
annihilating equations have y-degree at most m-1. The same one-place
encoding therefore acquires (8) with q+1 real variables and the same
structural and linear-height bounds as (4). If q=0, take T_sigma=I/m.

These local samples are processed independently. No compositum across
places is needed. A polynomial-coordinate representation in each
sample field gives an explicit bound ||Y||<=2^L with L polynomial in
the sample degree, matrix sizes and coefficient heights, LINEAR in
the latter heights. A root bound for the sample primitive element and
termwise bounds on its coordinate polynomials suffice. Thus

    lambda_min(T_sigma)>=1/(m||Y||)>=2^(-L)/m.          (9)

This uses no comparison of exact radical eigenvalues. Taking a common
rational lower bound delta>0 over the finitely many places prices the
precision needed for simultaneous approximation.

## 6. Acquiring one global totally positive-definite moment

Acquire an F-basis B_1,...,B_h, h<=m^2, of the Hermitian trace
annihilator of D_1,...,D_q. In real diagonal and real/imaginary
off-diagonal coordinates, a nonzero h-by-h minor of this basis matrix
stays nonzero at every embedding. Its inverse expresses each acquired
local moment uniquely as

    T_sigma=sum_l u_(sigma,l) sigma(B_l).

The coefficients u_(sigma,l) are real algebraic numbers in the local
sample field. Computing them uses only the selected field minor and
that one sample. Matrix and field determinant bounds control their
heights with a polynomial structural factor and a linear dependence
on current coefficient heights.

Here is a quantitative simultaneous approximation that does not form
a compositum of these sample fields. Let f_j=alpha^j, 0<=j<f. Acquire
the trace-dual basis f_j^* by inverting the rational matrix
Tr_(F/Q)(f_j f_k). For the embedding matrix V_(sigma,j)=sigma(f_j),

    (V^(-1))_(j,sigma)=sigma(f_j^*).

Consequently the unique real power-basis coefficient targets giving
the prescribed local coefficients are

    r*_(j,l)=sum_sigma sigma(f_j^*) u_(sigma,l).        (10)

Approximate each summand separately in its own real sample field,
sum rational approximations, and round to dyadic rational r_(j,l).
The targets in (10) need not be rational; the chosen approximations
are. Form the exact F-elements c_l=sum_j r_(j,l) f_j.

Choose explicit rational bounds C_B>=1 for all ||sigma(B_l)|| and
C_V>=1 for all |sigma(f_j)|. If every rounded coefficient has error
at most

    eta=delta/(4 h f C_B C_V),

then |sigma(c_l)-u_(sigma,l)|<=f C_V eta. Therefore

    T_*=sum_l c_l B_l,
    ||sigma(T_*)-T_sigma||<=delta/4                   (11)

at every place. Thus T_* is totally positive definite. Its traces
against the D_j vanish EXACTLY in F, since each B_l belongs to the
annihilator. Rounding need not preserve trace one, which is not an
output requirement. If desired, divide by its totally positive field
trace after construction.

The trace-dual basis is acquired by rational linear algebra; it is
not an assertion that the inverse embedding matrix is rational.
Root bounds, determinant bounds for the trace Gram and the selected
basis minor, and (9) give a precision bound polynomial in structural
degrees and LINEAR in current written heights. Real algebraic
approximation to that precision has polynomial degree, height and
precision cost. Formula (10) only sums approximate rational values;
there is no exact arithmetic across different sample fields.

Finally set X_*=R T_* R*. It is a moment in (2) and has range exactly
the terminal U. Preservation in Section 4 gives U_* contained in U;
the acquired X_* gives the reverse inclusion. This proves canonicality
and minimality, independently of the places and stresses selected
during the algorithm. If the terminal space is zero, the recorded
preserving reductions certify that (2) contains only zero; output X_*=0.

## 7. Written costs and the fixed original-bit exponent

Let H_j bound retained rational coefficient heights at the start of
round j, including the original field description. Field arithmetic,
chosen minors, characteristic coefficients, kernel bases and matrix
products have heights bounded by a polynomial in structural dimensions
times H_j+1. This follows from determinant/minor bounds after clearing
rational denominators; powers of the field primitive element have
degree bounded by the charged structural quantities.

The real sampling bound used above has sample degrees and arithmetic
cost at most (nM+1)^{O((t+2)^2)} and integer coefficient heights at most
the same structural factor times H_j+1. Its linear-height clause is
essential here. Selecting an irreducible rational factor, converting
the joint sample to the relative basis in Section 3, and discarding
the sample field preserve this form of bound. The relative conversion
only uses matrices of size at most the charged sample degree.

For an absolute constant c, enlarge the structural factor if necessary
so that every successful round obeys

    H_(j+1)+1 <= (nM+1)^(c(t+2)^2) (H_j+1).           (12)

There are at most t such rounds. At most f places are tested per
round, including failed calls. At termination, the f local systems
(8), the annihilator basis, trace-dual basis and simultaneous rounding
require one further factor of this form. In particular the required
precision in (11) is linear in the accumulated current height, up to
a structural factor. Polynomial bit arithmetic throughout therefore
gives (3), including output heights and all negative tests. There is
no growing compositum and no iteration that raises the ORIGINAL bit
length to a t-dependent exponent.

## 8. Why a single-place test matters

For a dyadic K containing sqrt(2), take M=3 and the single relation

    C=diag(1,sqrt(2),0).

At a place with sqrt(2)>0 this matrix is PSD of rank two; the first
descent gives U=K e_3. The moment diag(0,0,1) certifies that this is
the terminal space. Yet no nonzero F-multiple uC is totally PSD:
at a place with sqrt(2)<0 its first two nonzero entries have opposite
signs. Searching only for a totally PSD stress with coefficients in
F would miss this reduction.

A single F-valued relation can also produce f independent rational
scalar equations after literal expansion. In this example the map
X -> Tr(CX) is onto F by varying X_11. Even on quadratic expressions,
norm values span F: for a in F,
N_(K/F)(1+a)-1-N_(K/F)(a)=2a. The processor retains one relation
variable and one embedding variable instead of paying for that
literal scalar expansion.

## 9. Prior comparison and the compact-bank consequence

The prior
[rational iterative closure](ITERATED_RATIONAL_PSD_FACE_CLOSURE.md)
prices repeated coefficient descent for rational Hermitian relations.
The earlier
[one-step coefficient processor](POSITIVE_RELATION_COEFFICIENT_DESCENT.md)
supplies the characteristic-polynomial sampling and kernel-descent
ingredients. Here the relation-rank accounting is over F, chosen-place
descent returns to K after every round, and the terminal moment is
acquired by small-variable sampling followed by quantitative weak
approximation. The classical semidefinite alternative and log-det
multiplier equations are used explicitly in Section 5.

For an ACQUIRED bank of t exact field-valued Hermitian identities on
K^M, the complete closure, a canonical K-support and its totally
positive-definite moment certificate are thus acquired within (3).
If t and log(nM) are polylogarithmic in the original dimension, this
processing is quasipolynomial with a fixed original-bit exponent.
When an actual integral feature module is supplied, its intersection
with the acquired K-support can also be obtained by rational linear
equations and ordinary HNF. This keeps that original module; it does
not replace it by a larger full-field covariance lattice.

This consequence requires the identities to hold in F. Averaged-trace
identities do not meet its input contract. Neither this processor nor
its terminal certificate acquires a useful initial identity bank, an
integral moment at a prescribed energy, or a compatible original word.

In particular, universal Veronese relations alone do not supply a
proper support face. Pure powers x^s span Sym_K^s(V) in characteristic
zero. Choose finitely many such powers spanning that feature space;
the sum of their outer products is totally positive definite and
annihilates every Hermitian relation valid on all of them. Hence the
closure has full support for such universal relations. Threshold-
specific mixed identities require a separately acquired certificate.

The canonical output concerns the totally PSD K-MOMENTS in (2), not
all arithmetic consequences of their rank-one equations. The
rational-moment versus rational-word distinction in the prior
closure note persists. Clearing the terminal moment's denominators
is not a bound on its original energy. No unrestricted minimum
supplier or global quasipolynomial SVP theorem follows here.

Review record: author, root, Socratic peer and as-of/results full
saved-copy reviews through (12), Sections 1-9: PASS, no remaining corrections.
All mathematical work in this note is analytic and source-based.
