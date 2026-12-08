# A deterministic sparse-window catalogue on the entire cap

After the published short-frame acquisition, bounded-minor enumeration constructs a deterministic quasipolynomial catalogue of homogeneous half-degree receivers. For every nonzero original word through the acquired cap, and every prescribed sparse set of positions, a catalogue receiver has a nonzero scaled delta pattern there. Every receiver has the same exact full-label inverse as the earlier construction. No Gaussian sampling or additional coverage error is needed.

The operation is a composition of standard bounded-entry minor guessing with the [sparse-window decoder](SPARSE_ORBIT_WINDOW_ACQUISITION.md). [Folded rotation reports](../../FOLDED_ROTATION_REPORTS.md) already enumerate bounded hidden coefficient matrices and use maximal minors; [unknown-modulus affine hints](../dyadic-single-row/UNKNOWN_MODULUS_AFFINE_HINTS.md) already use bounded readings, pivot minors and adjugates. The [earlier half-degree receiver](../dyadic-single-row/ORBIT_ORTHOGONALITY_AND_HALF_DEGREE_READINGS.md) supplies the short lanes and balanced packing. The present composition gives deterministic postprocessing and coverage of **all nonzero capped words**, rather than a probabilistic catalogue covering only minima. It does not claim novelty for Cramer's rule, minor bounds, or exact packing.

A shared-variable version writes every local witness as a function of a small subset of one global reading array. Its description has quasipolynomial size without multiplying all local catalogue sizes. The resulting adjugate equations are identities, however; they do not themselves distinguish native low-energy words. The cost of contracting the network together with exact original membership and energy remains unbounded by this theorem.

## Input and a common bounded reading array

Use the setup and imported source bounds of [the sparse-window theorem](SPARSE_ORBIT_WINDOW_ACQUISITION.md). The original ordinary dimension is \(D=rn\), \(n\ge4\) is dyadic, \(J^n=-I\), and the positive integral metric is \(J\)-invariant. Put

\[
 m=n/2,\qquad T=J^2,\qquad E=\mathbb Q[T],\qquad c_D=64D.
\]

The published primal/dual approximate-minima operation acquires an incumbent \(B\) and \(2r\) integral dual lanes \(v_\ell\), \(0\le\ell<2r\), independent over \(E\). Their \(T\)-orbits form a rational dual basis, and

\[
 |\langle x,T^a v_\ell\rangle|\le A_0,
 \qquad A_0=c_D^2D,
 \qquad x\in L,\ q(x)\le B.                 \tag{1}
\]

These imported bounds include arbitrary nonfree modules and invariant integral metrics. The source quantum acquisition, its original-bit cost, and its failure budget remain separately charged. All statements below are deterministic conditional on these acquired data. No additional oracle for a shortest vector is used.

Write

\[
 z_{\ell,a}(x)=\langle x,T^a v_\ell\rangle,
 \qquad 0\le a<m,                              \tag{2}
\]

and extend these readings by \(z_{\ell,a+m}=-z_{\ell,a}\). Enumerate the \(D\) fixed dual rows \(q_b=T^{h_b}v_{\ell_b}\), with \(0\le h_b<m\). This is the common frame used by every pattern and chart. It need not generate the full integral dual.

## Enumerating an impulse by a nonzero minor

Fix \(S\subseteq\mathbb Z/m\mathbb Z\), \(0\in S\), \(t=|S|\ge1\), and let

\[
 \Delta=S-S\pmod m,\qquad j=|\Delta|\le\min(t^2,m).
\]

Order the representatives of \(\Delta\) in \([0,m)\), with zero first. For a nonzero rational source word \(x\), the \(j\)-by-\(D\) matrix

\[
 C^{\rm all}(x)_{a,b}=\langle x,T^a q_b\rangle
                  =z_{\ell_b,a+h_b}(x),\qquad a\in\Delta,       \tag{3}
\]

has row rank \(j\). Indeed the \(j\) vectors \(T^{-a}x\) are rationally independent: multiplication by a nonzero vector embeds the field \(E\) into its rational module, and the selected powers are independent. Evaluation against a rational dual basis preserves that rank. This holds for every nonzero capped lattice word, whether shortest or not.

Enumerate sets of \(j\) frame columns and all integral \(j\)-by-\(j\) matrices \(C\) with entries in \([-A_0,A_0]\). Reject a zero determinant. For every remaining guessed matrix form

\[
 d_C=\det C,\qquad \delta=|d_C|,\qquad
 c=\operatorname{sgn}(d_C)\operatorname{adj}(C)e_0,
 \qquad y_0=\sum_{b\ {\rm selected}}c_bq_b.                  \tag{4}
\]

Here \(e_0\) refers to the zeroth row of \(\Delta\). All rows and coefficients in (4) are acquired integral objects, even for a false guess. On the selected minor's correct entries, \(Cc=\delta e_0\), so

\[
 \langle x,T^a y_0\rangle=\delta\,1_{a=0}
                           \quad(a\in\Delta).             \tag{5}
\]

This directly uses the reading convention in (3). For a negative difference of two representatives of \(S\), reduction modulo \(m\) may change a sign. Every nonzero difference is required to have zero reading, so the signed wrap causes no change to (5); a zero difference comes only from equal representatives.

For exact public integer bounds, set

\[
 D_j=\left\lfloor\sqrt{j^j A_0^{2j}}\right\rfloor,
 \quad C_1=1,\quad
 C_j=\left\lfloor\sqrt{(j-1)^{j-1}A_0^{2j-2}}\right\rfloor
       \ (j\ge2),\quad Q_j=jC_jA_0.                       \tag{6}
\]

Hadamard gives \(1\le\delta\le D_j\) and \(|c_b|\le C_j\). Therefore, for every hypothesis and every original capped word,

\[
 |\langle x,T^a y_0\rangle|\le Q_j.                      \tag{7}
\]

The \(j=1\) case is included by \(C_1=1\): the selected nonzero reading is the scale and \(y_0\) is the selected row up to sign. This single-minor variant does not retain the smaller shortest-word saturation bound \(j^{j/2}\) for \(\delta\). The optional full-frame gcd refinement below recovers that scale with a larger certificate and its own coefficient bounds.

## Corrected lanes and an inverse on every hypothesis

For each matrix guess also enumerate integers \(d_{\ell k}\in[-A_0,A_0]\), \(0\le\ell<2r\), \(k\in S\). Define

\[
 v'_\ell=\delta v_\ell-\sum_{k\in S}d_{\ell k}T^{-k}y_0.
                                                               \tag{8}
\]

On the correct guesses, \(d_{\ell k}=z_{\ell,k}(x)\), and (5) proves \(\langle x,T^a v'_\ell\rangle=0\) for every \(a\in S\). The same original word occurs in all these identities.

Choose

\[
 H=Q_j+D_jA_0+tA_0Q_j,\qquad b=2H+1,\qquad
 y=y_0+\sum_{\ell=0}^{2r-1}b^{\ell+1}v'_\ell.             \tag{9}
\]

All \(2r+1\) component readings on every original capped word have magnitude at most \(H\), even when the guesses are false. Hence every coordinate of

\[
 a_y(x)=(\langle x,T^a y\rangle)_{0\le a<m}
\]

is an unambiguous balanced radix-\(b\) packing. On the correctly covered word,

\[
                         a_y(x)|_S=\delta e_0.            \tag{10}
\]

Each catalogue receiver is homogeneous and uses actual integral dual rows. Its scale \(\delta\) is a known positive integer; requiring (10) excludes zero.

For a proposed **full** label, unpack every coordinate into its \(2r+1\) digits, rejecting a nonzero final carry. Denote the \(y_0\) digits by \(a_{0,a}\) and the \(v'_\ell\) digits by \(a'_{\ell,a}\). Restore

\[
 \delta z_{\ell,a}
       =a'_{\ell,a}+\sum_{k\in S}d_{\ell k}a_{0,a-k},       \tag{11}
\]

with the signed wrap on \(a-k\). Reject a nonintegral division by \(\delta\). The restored \(D\) readings invert the fixed rational frame. Check original integral coordinates, original energy at most \(B\), and every supplied reading.

This decoder is sound on every hypothesis and recovers every actual capped word from its full label. A false guess can enlarge or change the set satisfying (10), but cannot invalidate the inverse or authorize an unverified output. There is no search over original words in this per-label operation.

## Catalogue and bit costs

For a fixed pattern, there are at most \(D^j\) column choices, \((2A_0+1)^{j^2}\) matrix-entry guesses, and \((2A_0+1)^{2rt}\) short-lane guesses. A zero determinant is rejected exactly. No separate scale enumeration is needed. Determinants, cofactors, original-row construction and the full-label inverse use polynomial written-bit work per trial.

Since \(A_0=D^{O(1)}\), \(j\le D\), and

\[
 \log D_j,\ \log Q_j,\ \log b=O(j\log(D+1)),
\]

the entire explicitly written catalogue has cost

\[
 \exp O\big((j^2+rt)\log(D+1)+t\log(m+1)\big)
                  \operatorname{poly}(\beta),             \tag{12}
\]

using the largest \(j\) among the patterns if all size-\(t\) patterns are requested. The exponent on original written length \(\beta\) is fixed. Initial short-frame quantum acquisition is an additional one-time cost, with its separately amplified source error. It is quasipolynomial in the fixed or polylogarithmic rank regime. Conditional on correct source bounds, catalogue coverage and decoding are deterministic; no Gaussian oracle or probabilistic hitting step remains.

A packed symbol has magnitude at most \((b^{2r+1}-1)/2\), so its logarithmic alphabet size is \(O(rj\log(D+1))\). Numerically listing **one symbol alphabet** costs an additional \(\exp O(rj\log(D+1))\); this is not included implicitly in a per-label inverse. Enumerating all complete \(m\)-coordinate labels can cost \(\exp O(rjm\log(D+1))\), and no quasipolynomial bound for that operation is claimed. For polylogarithmic \(r,t\), (12), the numerical single-symbol alphabet, and each supplied-label inverse are quasipolynomial.

## A shared-variable network instead of a product of catalogues

Keep one global array \(z=(z_{\ell,a})\) from (2), with each coordinate in the integer alphabet \([-A_0,A_0]\). All charts use these same variables. For each named pattern and selected column set, make the matrix entries in (3) deterministic functions of \(z\). Compute \(\delta(z)=|\det C(z)|\), the signed adjugate coefficients in (4), and \(d_{\ell k}(z)=z_{\ell,k}\). If \(\det C(z)=0\), set the coefficients and scale to zero and mark that chart inactive. There is no division on this branch. Active charts use the positive-scale catalogue convention above.

The controls involve at most \(j^2+2rt\) original coordinates. Duplicate entries and signed wrapped copies are the same global variable, not separate guesses. Put

\[
 r_a(z)=\sum_{b\ {\rm selected}}c_b(z)z_{\ell_b,h_b+a}.
\]

The full packed label at position \(a\) is the deterministic function

\[
 a_{y,a}(z)=r_a(z)+\sum_{\ell=0}^{2r-1}b^{\ell+1}
 \left(\delta(z)z_{\ell,a}
       -\sum_{k\in S}z_{\ell,k}r_{a-k}(z)\right).        \tag{13}
\]

Besides the controls, one coordinate uses at most \(j(t+1)+2r\) additional original coordinates: those for \(r_a\), the \(t\) values \(r_{a-k}\), and the \(2r\) current short-lane readings. Since \(0\in S\) gives \(j\ge t\ge1\), the total is at most

\[
 j^2+2rt+j(t+1)+2r\le3j^2+4rt.                         \tag{14}
\]

Consequently a deterministic functional table for each control or full-label coordinate can be written in

\[
             (2A_0+1)^{O(j^2+rt)}\operatorname{poly}(\beta)
                                                               \tag{15}
\]

bit operations. It lists each local input assignment with its unique output; it need not allocate a dense Cartesian product of all output alphabets. All outputs have the previously bounded bit lengths. Alternatively, keep determinant and adjugate arithmetic circuits with exact integer sign/zero gates rather than their full functional tables.

Attach every named chart, including its inactive branch, and every requested coordinate function to the same global \(z\). There are at most \(m^tD^j\) charts and \(m\) label coordinates per chart. Thus the network has quasipolynomial description size in the regime of (12), with no product of the local-catalogue cardinalities needed to **write** it. The auxiliary records are deterministic functions of the source variables, so each source assignment has one auxiliary assignment. No independent choice of unrelated local witnesses or unacquired histogram is being supplied.

Every nonzero rational source word has at least one active chart for each pattern, by the rank proof following (3). The network therefore contains a coherent witness for every such word. If a later procedure requests a particular active receiver, selecting it and supplying its remaining full label are still tasks to be charged; writing all functions does not perform those tasks.

## Why symbolic adjugates do not themselves select a word

Remove the positive-sign convention temporarily and use the polynomial quantities

\[
 \widetilde\delta(z)=\det C(z),\qquad
 \widetilde c(z)=\operatorname{adj}(C(z))e_0.
\]

The relation \(C(z)\widetilde c(z)=\widetilde\delta(z)e_0\) is a polynomial identity. Substituting the actual functions \(d_{\ell k}(z)=z_{\ell,k}\) into the corrected lanes makes their zero readings on \(S\) polynomial identities as well. Multiplying an active chart by the sign of its determinant gives the positive-scale form. Inactive charts are explicitly marked and never decoded by division.

Accordingly, replacing entry guesses by symbolic adjugates removes their catalogue-product representation cost, but creates no new test for being a minimum, lying in the lattice, or having low energy. The union of active charts covers every nonzero rational source vector, not just native short ones. Even on the entire finite integer reading box, a nonzero array has a rational source preimage and some active chart for every pattern. The shared-variable construction supplies witnesses without creating target discrimination.

For precision, let \(A\) now denote the fixed nonsingular integer matrix of the reading frame in the original lattice coordinates, so \(z=Ax\). Native membership and original energy are exactly

\[
 z\in\Lambda:=A\mathbb Z^D,
 \qquad q(x)=z^{\mathsf T}A^{-\mathsf T}GA^{-1}z\le B.   \tag{16}
\]

The full image \(\Lambda\), its HNF description and the rational energy matrix are acquired in polynomial written-bit time. This is prior joint arithmetic, not a new consequence of adjugates; see [short full-dual-frame gluing](SHORT_FULL_DUAL_FRAME_GLUING.md) and [the small-measurement joint processor](SMALL_MEASUREMENT_JOINT_TENSOR_PROCESSOR.md). Here the square frame need not generate the full dual, so \(\Lambda\) can have nontrivial index; no claim of primitive image is made.

The network must retain the exact global factors (16), and a nonzero-word condition, when used for original SVP. Those factors can couple all source coordinates. Their interaction with the local chart factors has no proved uniformly quasipolynomial contraction width, intermediate rank, or exact energy-fiber readout cost here. Conversely, an exponential number of represented branches does not preclude a compact successful contraction. This note gives a concrete shared representation and a deterministic all-cap supplier; it makes no lower-bound claim against another tensor architecture and no unconditional exact-SVP claim.

## Intrinsic scales by a full frame and bounded gcd certificates

The larger scale bound in (6) is not necessary if a small collection of
minors is combined. This refinement retains deterministic postprocessing
and reaches the intrinsic saturation index on a suitable chart. It uses
the existing [entrywise full-dual completion](GLOBAL_BOUNDED_DEGREE_MEMBERSHIP_CERTIFICATE.md)
and the bounded-minor/adjugate/gcd mechanisms of
[unknown-modulus affine hints](../dyadic-single-row/UNKNOWN_MODULUS_AFFINE_HINTS.md).
The point of this composition is a small complete certificate for the
intrinsic scale; neither integer gcd nor full-frame completion is new.

Let \(A\) be the square integer reading matrix from (16). Its geometric
dual rows satisfy \(\sqrt B\|q_b\|\le A_0\), by the source norm bound
underlying (1). Compute
\[
 K=\operatorname{round}(A^{-1}),\qquad R=I-KA.
\]
The nonzero rows of \(A,R\), now denoted \(p_1,\ldots,p_M\), generate
the entire original integral dual, since \(I=KA+R\). Here \(M\le2D\).
Moreover \(R=(A^{-1}-K)A\), so the triangle inequality gives
\[
 \sqrt B\|p_b\|\le H_*:=c_D^2D^2.                         \tag{17}
\]
This loose integer bound covers both matrices. Exact inversion and
rounding have polynomial written-bit cost. There is no new quantum call,
quotient sampling, factoring, or index enumeration. These base rows need
not be closed under \(T\).

For the proof fix a nonzero original capped word \(x\) and a pattern
\(S,\Delta\). Put
\[
 U_x=\sum_{a\in\Delta}\mathbb ZT^{-a}x,\qquad
 V_x=L\cap(U_x\otimes\mathbb R),\qquad I_x=[V_x:U_x].
\]
Negative powers match the matrix below; because
\(\Delta=-\Delta\pmod m\), they define the same orbit sublattice as
positive powers, up to signs. The matrix
\[
 F(x)_{a,b}=\langle x,T^ap_b\rangle
           =\langle T^{-a}x,p_b\rangle
 \quad(a\in\Delta,\ 1\le b\le M)
\]
has rank \(j\), and its entries have magnitude at most \(H_*\). The
\(p_b\) generate the full dual, and \(V_x\) is primitive in \(L\).
Their restrictions therefore generate \(V_x^*\). Evaluation on the
displayed basis of \(U_x\) gives an image of index \([V_x:U_x]\)
in \(\mathbb Z^j\). The determinantal-divisor identity gives
\[
 I_x=\gcd\{|\det F(x)_{\mathcal C}|:|\mathcal C|=j\}.      \tag{18}
\]
Zero determinants do not affect this gcd. This uses the same
saturation/image duality as the
[joint-index audit](SMALL_SPAN_INDEX_AND_FIBER_AUDIT.md).

Use the exact integer bounds
\[
 D_*=\left\lfloor\sqrt{j^jH_*^{2j}}\right\rfloor,\qquad
 C_*=
 \begin{cases}
 1,&j=1,\\
 \left\lfloor\sqrt{(j-1)^{j-1}H_*^{2j-2}}\right\rfloor,&j>1,
 \end{cases}
 \quad Q_0=jC_*H_*,
 \quad k_*=1+\lfloor\log_2D_*\rfloor .                   \tag{19}
\]
Starting from a nonzero minor, add a minor whenever it strictly reduces
the running gcd. Each strict reduction at least halves that positive
integer. Some list of at most \(k_*\) nonzero minors thus has gcd
\(I_x\). This proves existence of a bounded certificate; it does not
require inspecting the unknown \(F(x)\).

Enumerate lists of between one and \(k_*\) named column sets and bounded
integer entry guesses for their square matrices. Reject singular guesses.
For a list of length \(k\), let \(a_i=|\det C_i|\), and let \(y_i\)
be its signed-adjugate row as in (4), now built from the \(p_b\).
Then
\[
 1\le a_i\le D_*,\qquad \sqrt B\|y_i\|\le Q_0 .
\]
On correct entries its \(\Delta\)-readings are \(a_ie_0\). Compute
\(g=\gcd(a_1,\ldots,a_k)\) and integer coefficients satisfying
\[
 \sum_i\lambda_i a_i=g,\qquad |\lambda_i|\le1+kD_* .     \tag{20}
\]
For this bound start with any extended-gcd coefficients, reduce those
with \(i\ge2\) to residues in \([0,a_1-1]\), and adjust the first
coefficient to keep the sum \(g\). The adjusted first coefficient is integral and
has absolute value at most \(1+(k-1)D_*\). This is a deterministic
rule, with no search for short Bezout coefficients.

Set
\[
 y_0=\sum_{i=1}^k\lambda_i y_i,\qquad \delta=g,\qquad
 Q_*=k_*(1+k_*D_*)Q_0 .                                \tag{21}
\]
Every hypothesis gives an integral dual row with
\(\sqrt B\|y_0\|\le Q_*\). On correct entries its
\(\Delta\)-readings equal \(\delta e_0\). For the suitable list
guaranteed after (19), \(\delta=I_x\).
The shortest-word and all-cap scale filters differ:
\[
 \begin{array}{ll}
 x\text{ shortest}:& I_x\le j^{j/2},\\[2pt]
 0<q(x)\le B:& I_x\le(jc_D^2)^{j/2}.
 \end{array}                                           \tag{22}
\]
For the second line, Hadamard gives \(\det U_x\le B^{j/2}\),
while Hermite gives \(\det V_x\ge(\mu/j)^{j/2}\); use
\(B\le c_D^2\mu\). For a shortest word, replace \(B\) by \(\mu\)
in Hadamard's bound. Filtering to the integer part of the appropriate
bound therefore retains an intrinsic-scale chart for each word in the
stated scope. The smaller filter need not cover every capped word.

Use this \(y_0,\delta\) in (8), still guessing the original short-lane
readings \(d_{\ell k}\in[-A_0,A_0]\). If \(\delta_{\max}\) is the
chosen filter bound, replace (9) by
\[
 H_{\rm pack}=Q_*+\delta_{\max}A_0+tA_0Q_*,
 \qquad b=2H_{\rm pack}+1 .                             \tag{23}
\]
The all-hypothesis proof and inverse (11) are unchanged: restore the
old lane readings, divide by the known positive \(\delta\), reject a
nonintegral result, and check the original word and energy. False
entry guesses still define valid rows and obey these bounds. With
the all-cap filter, every nonzero original capped word is covered
for every pattern, with no additional success probability.

A named list has at most \(M^{jk_*}\) support choices,
\((2H_*+1)^{k_*j^2}\) entry guesses, and
\((2A_0+1)^{2rt}\) lane guesses. The explicit catalogue costs
\[
 \exp O\big((k_*j^2+rt)\log(D+1)+t\log(m+1)\big)
                  \operatorname{poly}(\beta).           \tag{24}
\]
Here \(k_*=O(j\log(D+1))\); the bound is quasipolynomial when
\(r,t\) are polylogarithmic, and the exponent on original written
length \(\beta\) stays fixed. Extended gcd and all other arithmetic
use polynomial written-bit work per trial. The initial published
source acquisition and its explicit failure budget remain separate;
all operations in this section are deterministic after that source
succeeds. A packed symbol has logarithmic alphabet size
\(O(rj\log(D+1))\). Numerical single-symbol alphabet enumeration
adds an \(\exp O(rj\log(D+1))\) factor; enumeration of full labels
is not included.

For the shared representation include
\[
 z_{b,a}=\langle x,T^ap_b\rangle,\qquad 0\le a<m,
\]
as well as the original lane readings, already present among these
rows. There are at most \(2Dm=O(D^2)\) variables bounded by \(H_*\),
with rational rank \(D\). Exact image/HNF constraints retain their
correlations; these coordinates are not replaced by independent
intervals. Gcd and the specified Bezout rule are deterministic
finite-table functions of the minor entries, rather than polynomial
identities. A list with any zero minor is inactive, as is a failed
scale filter. Each active chart uses the signed-adjugate identities
and inverse above.

The controls use at most \(k_*j^2+2rt\) common coordinates. One packed
label coordinate uses at most another \(k_*j(t+1)+2r\), for a total
of at most \(3k_*j^2+4rt\). Its functional table is therefore acquired
within (24). The number of named lists and patterns is also covered
by that bound. All charts attach to one shared source array without
multiplying their catalogue cardinalities.

With the all-cap filter, this network still supplies a chart for
every nonzero capped word; within that cap, chart existence supplies
no new target discrimination. The smaller shortest-word filter can
be non-tautological on longer capped words: already for \(j=1\) it
can remove nonprimitive words. Its coverage of every minimum is
proved, but its effect on global contraction or minimum selection
is not bounded here. This distinction does not discard the filter
as a potentially useful additional constraint.

The refinement matches the Gaussian theorem's intrinsic scale on
shortest-word charts, but not its geometric row bound. The
deterministic bound (21) pays for cofactors and Bezout coefficients
in a full frame and can be much larger than the Gaussian receiver's
directly controlled norm. The Gaussian construction thus retains
a distinct width guarantee. Neither construction supplies a
uniformly quasipolynomial procedure for selecting the remaining
readings and joining all windows.

## Scalar windows do not automatically give field-linear cuts

The window and guessed-entry constraints are rational affine equations.
Their small number does not make them polynomial equations in a small
number of field parameters. Precisely, if E has degree m over Q and
a nonempty rational affine subspace of E^p has rational codimension
s<m, it is Zariski dense over E.

To prove this, translate to a Q-linear subspace W. For every nonzero
v in E^p, the equations for lambda v to lie in W impose at most s
rational linear conditions on the m-dimensional space of lambda in E.
Choose a nonzero such lambda. If an E-polynomial P vanishes on W, then
P(t lambda v)=0 for all rational t. Each homogeneous part P_k therefore
satisfies lambda^k P_k(v)=0. This holds for every v, so P=0.
Translating the polynomial proves the affine assertion.

In particular, when a nonempty fixed chart imposes fewer than m
independent rational equations, those equations alone imply no nonzero
holomorphic E-polynomial, regardless of degree. This assertion concerns
the underlying affine space before the energy cap and bounded integer
conditions. It does not restrict additional cap-certified relations,
nonholomorphic polynomials, or SOS/tensor constructions using those
conditions. Polynomial rigidity can be applied once such additional
equations have actually been acquired.

There is also an exact dimensional issue with restarting the published
module algorithm on a pinned affine fiber. After s independent scalar
pins its homogeneous kernel has ordinary rank D-s. If 1<=s<n, then
v_2(D-s)=v_2(s), since the dyadic n divides D. Any power-of-two
cyclotomic field acting on this kernel must have degree dividing D-s,
hence degree at most 2^v_2(s)<=s. Its module rank is therefore at least
(D-s)/s, even if the new marking is unrelated to the old one.
Polylogarithmically many pins do not preserve the high-degree,
small-module-rank interface this way. A complete subfield stride can
retain its subfield action, with the corresponding larger module rank.

The all-cap construction above avoids that reacquisition issue by
retaining the original frame and cap under subsequent adaptive filters.
It still does not bound contraction with the original membership and
energy factors. The density and rank observations are scope checks for
this recursion, not lower bounds for other tensor algorithms.

## Review status

The root and proof auditor independently checked the catalogue derivation before writing. The as-of auditor and Socratic peer independently derived and checked the shared-coordinate dependence count and the symbolic-identity scope. The root and as-of auditor completed full saved-text review of the original catalogue and shared-variable sections. The root and proof auditor independently checked the intrinsic-scale refinement before writing and then passed its full saved-text review, with the bounded-coefficient wording after (20) clarified. The scalar-window scope subsection passed saved-text reviews by the root, proof auditor and as-of auditor. No mathematical executable, import, fixture, replay, or frozen artifact was run or changed.


