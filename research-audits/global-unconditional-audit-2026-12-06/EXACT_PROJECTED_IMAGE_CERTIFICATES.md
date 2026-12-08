# Exact projected-image certificates from short integral measurements

For every supplied short integral measurement space, one can deterministically
acquire a compact integer-valued SOS whose real zeros inside the projected
cap are exactly the actual image-lattice points. The construction uses HNF
and nearest-plane rounding, with polynomial preprocessing. Its degree is
\(O(\sqrt d\max(1,\sqrt B R))\) in real measurement dimension \(d\), and its
cap supremum is less than \(1/64\). No search for a passing polynomial or
unknown strict margin is needed for this general real-polynomial interface.

The construction completes the local integrality information. It does not
compute the minimum energy of the original integer fibers. Small field rank
does not identify those two tasks.

Status: the root, proof auditor, and Socratic peer completed full saved-text
review of the entire note, including the affine extension, cost scopes,
and marginal-price double-count example. All three reviews passed.
This note is analytic: no mathematical executable, source import, experiment,
compilation, or historical replay accompanied it.

## Input and the actual projected metric

Let the original lattice be \(\mathbb Z^N\), with a positive rational Gram
matrix \(G\). Supply an integral full-row-rank measurement matrix
\(P\in\mathbb Z^{d\times N}\), \(d\ge1\), and a rational cap \(B>0\). Set

\[
 \Lambda=P\mathbb Z^N\subseteq\mathbb Z^d,\qquad
 K=PG^{-1}P^T,\qquad
 E_B=\{y\in\mathbb R^d:y^TK^{-1}y\le B\}.                 \tag{1}
\]

The matrix \(K\) is positive definite. The real image of the original cap
is exactly \(E_B\), because the least real source energy at output \(y\) is
\(y^TK^{-1}y\). This is the quotient metric from
[the small-measurement processor](SMALL_MEASUREMENT_JOINT_TENSOR_PROCESSOR.md).

Write \(R^2>0\) for a supplied rational upper bound on
\(\max_i K_{ii}\), and put \(W=\sqrt B R\). Thus each original measurement
row has squared dual norm at most \(R^2\), and

\[
 |y_i|\le W\quad\text{for every }y\in E_B.                 \tag{2}
\]

All square-root bounds below are implemented by exact rational squared
comparisons. No floating-point acceptance is used.

The integrality of \(P\) matters: it makes the coordinate functionals
integer-valued on \(\Lambda\). A rational measurement map can first be
cleared, with its clearing factors and resulting \(W\) charged. There is
no assertion that arbitrary rational measurement spans admit a
dimension-only bound on this numerical width. For Gaussian measurements,
the theorem applies directly to their real and imaginary rows when the
measurements are Gaussian-integer-valued on the original source; then
\(d\) is twice their Gaussian rank after removing dependencies.

## A short generating frame of the complete image dual

Use row covectors and the functional dual

\[
 \Lambda^\vee=\{c\in\mathbb Q^{1\times d}:c\Lambda\subseteq\mathbb Z\},
 \qquad \|c\|_K^2=cKc^T.                                  \tag{3}
\]

HNF acquires a column basis \(H\) of \(\Lambda\), with original integer
lifts if desired. The rows \(c_1,\ldots,c_d\) of \(H^{-1}\) form a basis
of \(\Lambda^\vee\). They need not be short. Since
\(\Lambda\subseteq\mathbb Z^d\), the standard rows \(e_i\) lie in
\(\Lambda^\vee\), and \(\|e_i\|_K\le R\).

For each \(c_j\), apply exact Babai nearest-plane in the lattice
\(\mathbb Z^d\), with its standard row basis and metric \(K\). If the
returned integer row is \(z_j\), retain

\[
 r_j=c_j-z_j.                                               \tag{4}
\]

Let \(e_i^*\) denote the Gram--Schmidt vectors of that standard basis.
Backward nearest-plane rounding gives

\[
 r_j=\sum_i\epsilon_i e_i^*,\qquad |\epsilon_i|\le\tfrac12,
 \qquad
 \|r_j\|_K^2
 \le\tfrac14\sum_i\|e_i^*\|_K^2
 \le\tfrac d4 R^2.                                        \tag{5}
\]

No reduced-basis assumption is used. The final inequality follows from
\(\|e_i^*\|_K\le\|e_i\|_K\le R\).

Retain all standard rows first, so \(a_i=e_i\) for \(1\le i\le d\),
followed by the nonzero residuals, calling the resulting rows
\(a_1,\ldots,a_M\), where \(d\le M\le2d\). They generate the
**entire** \(\Lambda^\vee\): every retained row belongs to that dual, and
\(c_j=z_j+r_j\) expresses every original dual basis row using them. Thus

\[
 \operatorname{span}_{\mathbb Z}\{a_j\}=\Lambda^\vee,
 \qquad
 \nu:=\max_j a_jKa_j^T\le\max(1,d/4)R^2.                  \tag{6}
\]

HNF, rational Gram--Schmidt, rounding, and the displayed identities have
polynomial bit cost in \(N,d\) and the written input. Gram--Schmidt
denominators are controlled by rational Gram minors; no loop over the
numerical index \([\mathbb Z^d:\Lambda]\) occurs. Also
\(a_jP\) is an integral original-coordinate row, which can be checked
directly. Its squared original dual norm is \(a_jKa_j^T\).

This is precisely the nearest-plane generating-frame operation of
[adaptive interval degree](ADAPTIVE_INTERVAL_FRAME_DEGREE.md), applied to
the actual image dual and its contained standard coordinate lattice.
It does not require exact SVP or a short basis of \(\Lambda^\vee\).

## The acquired SOS and its fixed strict margin

Choose the least positive integer \(m\) satisfying

\[
 m^2\ge 2d,\qquad m^2\ge B\nu.                             \tag{7}
\]

Using (6), this gives
\(m=O(\sqrt d\max(1,W))\). Define

\[
 f_m(T)=\binom{T+m}{2m+1}
       =\frac{\prod_{u=-m}^{m}(T-u)}{(2m+1)!},\qquad
 F_P(y)=\sum_{j=1}^M f_m(a_jy)^2.                          \tag{8}
\]

The prior [interval construction](INTEGER_INTERVAL_SPARSE_TENSOR_CERTIFICATES.md)
proves that \(f_m\) is integer-valued at every integer, has simple real
roots exactly \(-m,\ldots,m\), and satisfies

\[
 \sup_{|T|\le m}|f_m(T)|\le\frac{1}{4(2m+1)}.             \tag{9}
\]

Every \(a_j\) is integer-valued on \(\Lambda\), so \(F_P\) is
nonnegative and integer-valued there. Cauchy--Schwarz in the quotient
metric and (7) give \(|a_jy|\le\sqrt{B\nu}\le m\) on \(E_B\).
Consequently

\[
 0\le F_P(y)
 \le\frac{M}{16(2m+1)^2}
 \le\frac{2d}{16(2m+1)^2}
 <\frac1{64}\qquad(y\in E_B).                             \tag{10}
\]

The last inequality is strict because \((2m+1)^2>4m^2\ge8d\).
The degree is exactly

\[
 \Delta=4m+2=O(\sqrt d\max(1,\sqrt B R)).                  \tag{11}
\]

No extra power of the SOS is required. The maximum with one in (11)
cannot simply be suppressed: an original nonzero capword may lie in
\(\ker P\), and the hypotheses do not force \(\sqrt B R\ge1\).

For every real \(y\), the SOS vanishes exactly when every \(a_jy\) is
an integer in \([-m,m]\). Full dual generation in (6) then implies
\(y\in(\Lambda^\vee)^\vee=\Lambda\). Conversely, every image-lattice
point in \(E_B\) meets all these interval bounds. Hence

\[
 E_B\cap\{F_P=0\}=E_B\cap\Lambda.                         \tag{12}
\]

The complete real zero set is finite and contained in \(\Lambda\), since
the retained standard rows bound all \(y_i\) by \(m\). It may contain
image points outside \(E_B\). Pulling (8) back by \(P\) preserves all
original through-cap words and their original integer fibers.

## A split radical presentation with only d+1 equations

Retain the \(d\) unpowered coordinate equations \(f_m(y_i)=0\).
Their ideal \(I_0\subseteq\mathbb Q[y_1,\ldots,y_d]\) has quotient

\[
 \mathbb Q[y]/I_0
 \cong\prod_{u\in\{-m,\ldots,m\}^d}\mathbb Q.             \tag{13}
\]

At each factor, the residual summands in \(F_P\) are squares of rational
numbers. Their sum vanishes exactly when all of them vanish. Thus

\[
 (I_0,F_P)=(I_0,\ f_m(r_jy)\text{ for every retained }r_j). \tag{14}
\]

These ideals are radical and split over \(\mathbb Q\): adjoining the
residual equations merely deletes factors of (13). Their common complex
points are precisely the rational, real zero set described above.
The single SOS equation alone is not asserted to define that complex
finite variety or a radical ideal.

This is the existing finite-grid radicality argument, used on the
standard measurement coordinates. A short dual **basis** is unnecessary
for either (12) or (13)--(14).

## Optional full value normalization

The redundant SOS is integer-valued, but its full integer value ideal
need not be the unit ideal. This is irrelevant to the strict certificate
(10). If primitive value content is desired, acquire it exactly.

Substitute the acquired image basis \(y=Hz\). The polynomial
\(F_P(Hz)\) has degree \(\Delta\). The lower integer simplex

\[
 z=\alpha\in\mathbb Z_{\ge0}^d,\qquad |\alpha|\le\Delta    \tag{15}
\]

has \(\binom{d+\Delta}{d}\) points. The integer-Newton argument from
[complete value acquisition](INTEGER_VALUED_POLYNOMIAL_IMAGE_ACQUISITION.md)
shows that their values generate exactly the integer span of all values
on \(\Lambda\). Let their positive gcd be \(g\). It is nonzero because
\(F_P\) is a nonzero polynomial and a full lattice is Zariski dense.
Then \(F_P/g\) is integer-valued with full value ideal \(\mathbb Z\),
has the same zeros, and retains the strict bound (10). A unit value ideal
does **not** assert that the polynomial actually attains the value one.
The optional cost is \((m+d)^{O(d)}\) times a fixed polynomial in the
written input height; no separate-column normalization is substituted.

## Exact tables and completeness of the general fixed-image gate class

There is also a direct finite table. Enumerate

\[
 y\in\mathbb Z^d,\qquad |y_i|\le\lfloor W\rfloor,          \tag{16}
\]

and retain exactly the points with \(H^{-1}y\in\mathbb Z^d\) and
\(y^TK^{-1}y\le B\). This returns all of \(\Lambda\cap E_B\), using at
most \((2\lfloor W\rfloor+1)^d\) membership and energy tests. HNF lifts
can attach an original integer word to each image point, but those lifts
are not claimed to have energy at most \(B\).

Every sound integer-valued strict whole-\(E_B\) polynomial gate must
vanish at every point of \(\Lambda\cap E_B\). This includes Gaussian
ideal-valued gates with their full nonzero-value threshold. Conversely,
(8) is an acquired gate whose real zeros within \(E_B\) are exactly that
set. Therefore the common real zero locus inside \(E_B\) of **all** such
general real/conjugated polynomial gates is exactly \(\Lambda\cap E_B\).

This is a statement about the exact projected lattice points, not their
convex hull. It does not assert completeness of a holomorphic-only,
homogeneous-only, fixed norm-ray, or prescribed factor-kernel bank: the
SOS (8) need not belong to those restricted families.

## Costs and the all-input short-frame application

Frame preprocessing has polynomial bit cost in \(N,d,\beta\), where
\(\beta\) includes all written matrices and caps. A factored circuit for
(8) uses \(O(M(d+m))\) arithmetic operations in image coordinates;
forming its original rows adds polynomial work in \(N,d\). The factorial
has \(O(m\log(m+1))\) bits. All rational row and intermediate heights
are charged. Constructing the circuit costs polynomial work in these
quantities, with a fixed exponent on the original input height.

If expanded \(d\)-variable arrays, the table, or the full Newton value
module are requested, charge \((1+m+d)^{O(d)}\operatorname{poly}(N,\beta)\).
No large-degree circuit is silently treated as a small expanded array.
Thus \(d=\operatorname{polylog}N\) and dimension-polynomial \(W\) give
quasipolynomial acquisition and table costs with fixed original-bit exponent.

The [global frame theorem](GLOBAL_BOUNDED_DEGREE_MEMBERSHIP_CERTIFICATE.md)
already acquires an incumbent \(B\) and independent integral dual rows
with

\[
 \mu\le B\le(11N)^2\mu,\qquad
 \|p_i\|_{G^{-1}}\le\frac{11N^2}{\sqrt\mu}.               \tag{17}
\]

Any selected independent \(d\)-row subset therefore satisfies
\(W\le121N^3\). The present construction gives every such subset a
certificate of degree \(O(\sqrt d\,N^3)\) and its complete local table.
Trying all subsets of at most a prescribed polylogarithmic size still
costs \(N^{O(d)}\operatorname{poly}(\beta)\), after separately charging
the published quantum source calls and their failure convention. Gaussian
row pairs can be supplied by the corresponding integral isometric action,
with exact dependencies removed and the actual real dimension charged.
This applies to the previously established source scope, including nonfree
modules and arbitrary invariant metrics. It adds no new quantum call.

## The source-energy operation that is still needed

For \(y\in\Lambda\), let

\[
 \psi(y)=\min\{x^TGx:x\in\mathbb Z^N,\ Px=y\}.            \tag{18}
\]

The table records the cheaper real value \(y^TK^{-1}y\), not (18).
If \(x_y\) is an acquired integer lift and \(T\) is a saturated basis
of \(\ker_{\mathbb Z}P\), set
\(M_T=T^TGT\) and \(t_y=-M_T^{-1}T^TGx_y\). When the kernel is nonzero,
completion of the square gives the exact identity

\[
 \psi(y)=y^TK^{-1}y+
 \min_{z\in\mathbb Z^{N-d}}(z-t_y)^TM_T(z-t_y).            \tag{19}
\]

For a zero-dimensional kernel the second term is absent. At \(y=0\),
the shortest-**nonzero** objective needs its separate zero exclusion.
The affine CVP term in (19) is not priced by the small output dimension.

A useful exact join retains least attained source energy and a witness
for each exterior Gram response, original gluing class, and zero flag.
The already proved [Gram-interface recursion](../../GRAM_INTERFACE_PREPARATION.md)
shows why these keys permit min-plus joining with \(O(NW_{\rm state}^2)\)
pair tests. The present tables supply complete local integrality factors;
they do not bound that recursion's state count, acquire arbitrary large
fiber costs, or turn small cyclotomic field rank into small rational
interaction rank. The existing
[projected-fiber distinction](PROJECTED_FIBER_COST_AND_CONDITIONING.md)
continues to apply to every gate in this note.

Exact marginal fiber prices also cannot be added just because their real
projectors are orthogonal. On \(\mathbb Z^2\) with
\(q(x)=x_1^2+x_2^2\), take \(P_+x=x_1+x_2\) and
\(P_-x=x_1-x_2\). Their real quotient energies are
\(q_{{\rm out},\pm}(y)=y^2/2\), whose pullbacks sum exactly to \(q\).
But \(\psi_+(1)=\psi_-(1)=1\), so at the original word \((1,0)\),

\[
 \psi_+(P_+x)+\psi_-(P_-x)=2>q(x)=1.                      \tag{20}
\]

The separate integer corrections have counted energy twice. The existing
[same-variable tensor composition](COMPACT_TENSOR_GRAM_AND_COMPOSITION.md)
requires an actual nonnegative energy decomposition
\(q=q_0+\sum_iq_i\), with each local lower certificate proved for its
assigned \(q_i\). Alternatively the Gram-interface recursion carries
compatible representatives and charges each cross term once. Neither
procedure permits replacing a sum of real projector prices by unrelated
full-source marginal minima.

## Affine sections without paying their origin as numerical width

The construction also applies after a supplied exact integer-affine
restriction

\[
 x=x_0+Sz,\qquad z\in\mathbb Z^s,                         \tag{21}
\]

where \(x_0\) and the full-column-rank matrix \(S\) are integral original
coordinates. The written section is part of the input; a saturated HNF
kernel supplies such a section for attained integer linear conditions.
For \(s=0\), there is only the word \(x_0\), checked directly.

For \(s>0\), compute

\[
 M_S=S^TGS,\quad z_c=-M_S^{-1}S^TGx_0,\quad
 x_c=x_0+Sz_c,\quad q_c=x_c^TGx_c,\quad B_0=B-q_c.         \tag{22}
\]

The real section minimum is \(q_c\ge0\), and
\(q(x_0+Sz)=q_c+(z-z_c)^TM_S(z-z_c)\). If \(B_0<0\), the real section
cap is empty and so is its integer cap. Otherwise retain

\[
 a=Px_0,\quad y_c=Px_c,\quad \Lambda_0=PS\mathbb Z^s,
 \quad K_0=PSM_S^{-1}S^TP^T.                              \tag{23}
\]

If \(PS\) has dependent rows, select independent original measurement
rows and keep the exact affine equations for every remaining output
coordinate. Apply the following construction on that independent output
space, whose dimension is again denoted \(d\). For image rank zero the
output is the constant \(a\); this alone does not decide whether the
positive-dimensional section has an integer word in its cap.

In the positive-rank output space, \(K_0\) is positive definite and the
real projected section cap is

\[
 E_0=\{y:(y-y_c)^TK_0^{-1}(y-y_c)\le B_0\}.               \tag{24}
\]

The operator \(G^{1/2}S(S^TGS)^{-1}S^TG^{1/2}\) is an orthogonal
projector. Therefore

\[
 K_0\preceq PG^{-1}P^T,\qquad 0\le B_0\le B.              \tag{25}
\]

The same original coordinate norm bound \(R\) is available. Acquire the
nearest-plane generating frame \(a_j\) for \(\Lambda_0^\vee\) using
\(K_0\), exactly as above, with
\(\nu_0=\max_j a_jK_0a_j^T\le\max(1,d/4)R^2\).
For every retained row choose a fixed nearest integer

\[
 t_j=\operatorname{round}\bigl(a_j(y_c-a)\bigr).           \tag{26}
\]

The reading \(a_j(y-a)-t_j\) is integer-valued on the actual image coset
\(a+\Lambda_0\). Throughout \(E_0\) its absolute value is at most
\(\sqrt{B_0\nu_0}+1/2\). Choose the least positive integer \(m_0\) with

\[
 m_0^2\ge2d,\qquad (m_0-\tfrac12)^2\ge B_0\nu_0,         \tag{27}
\]

and form

\[
 F_{\rm aff}(y)=\sum_j
   f_{m_0}\bigl(a_j(y-a)-t_j\bigr)^2.                     \tag{28}
\]

The previous proof gives, with the retained affine output equations,

\[
 \sup_{E_0}F_{\rm aff}<1/64,\qquad
 E_0\cap\{F_{\rm aff}=0\}=E_0\cap(a+\Lambda_0),\qquad
 \deg F_{\rm aff}=O(\sqrt d\max(1,W)).                    \tag{29}
\]

In particular all real zeros lie in the actual affine image. Retaining
the standard-row interval equations
\(f_{m_0}(y_i-a_i-t_i)=0\), together with the SOS, again gives a finite
split radical ideal. The argument is (13)--(14) on the translated
integer grid. No claim of integer-valuedness outside the prescribed
image coset is needed.

The exact table can be enumerated in the integer coordinate intervals
\(|y_i-(y_c)_i|\le\sqrt{B_0(K_0)_{ii}}\), then filtered by actual coset
membership and (24). There are at most \((2\lceil W\rceil+1)^d\) such
tuples. The center, the origin \(x_0\), and the shifts \(t_j\) affect
written bit lengths, not these numerical widths. All linear algebra and
rounding are polynomial in the **written section data**. This does not
assert a uniform original-bit bound for an arbitrary long history of
newly generated sections; such a history must retain its separately
proved height and total-work accounting.

Exact affine-coset scalar integrality was already characterized in
[the all-level grid audit](ALL_LEVEL_GRID_SOS_BOUNDARY.md), and the
[projected-fiber note](PROJECTED_FIBER_COST_AND_CONDITIONING.md) already
keeps the fixed-image obstruction under legitimate translations and
branches. The additional composition here acquires a finite short frame
and bounded-degree strict SOS uniformly in the written affine origin.
It still does not compute the integer lift-energy correction in that
section or bound the number of branches.

## Provenance and precise advance

The binomial interval polynomial, generating-frame completion, compact SOS,
and split radical grid are prior constructions in the
[interval](INTEGER_INTERVAL_SPARSE_TENSOR_CERTIFICATES.md),
[adaptive](ADAPTIVE_INTERVAL_FRAME_DEGREE.md), and
[global](GLOBAL_BOUNDED_DEGREE_MEMBERSHIP_CERTIFICATE.md) notes.
Exact image HNF and joint integer-Newton value acquisition are already in
[the small-measurement processor](SMALL_MEASUREMENT_JOINT_TENSOR_PROCESSOR.md).

The composition here applies nearest-plane completion to the functional
dual of the **actual** measurement image, obtaining a complete local
integrality certificate for every short integral measurement space with
the stated degree and fixed margin. It resolves polynomial acquisition
for that general real/conjugated interface. It does not provide a proper
field-rank cut, a uniformly successful restricted holomorphic bank, or the
global minimum-energy readout required for unconditional exact SVP.
