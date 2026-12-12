# Selecting a lower metric for a conductor cut

For a fixed rational conductor chart, the lower metric can be searched rather
than supplied. The search uses ordinary homogeneous SVP at half the field
degree as its separation oracle. It has a polynomial bit bound with an
explicit margin; an integral incumbent supplies that margin automatically.
The total quasipolynomial statement below includes all the resulting oracle
inputs. It does not assert that every input has a successful chart.

[The exact metric-cut replay](../code/experiments/conductor_metric_cut.py) implements
one affine metric slice and mixed recovery using a complete finite catalogue
for that fixture. It does not implement the general ellipsoid oracle.

## The convex programs

Use the notation of [affordable conductor cuts](AFFORDABLE_CONDUCTOR_CUTS.md).
The parent has degree $2m$, $m\ge2$, and coordinates $a+\zeta b$.
Its common projection is a projective module $A$ of rank $r$ over
$S=\mathbb Z[\eta]$, $\eta=\zeta^2$. Put $D=rm$. In an integer basis
of $A$, let $J$ represent multiplication by $\eta$, let
$\Pi=I-J$, and write the parent Gram matrix in the corresponding rational
pair chart as $G$. The variables are a symmetric matrix $Q$ and scalars
$d,h\ge0$, subject to

\[
 J^{\mathsf T}QJ=Q,\qquad Q\succ0,\qquad
 \operatorname{diag}(Q,Q)\preceq G,\qquad
 d\le Q[x]\ (0\ne x\in A),\quad
 h\le Q[x]\ (0\ne x\in\pi A),\quad \pi=1-\eta.       \tag{1}
\]

Each constraint is convex. Search separately with one of the linear objectives

\[
 F_e=(1+e)d+h/2,\qquad
 F_\theta=d+(1+\theta)h/2,\qquad F_{\rm pure}=2d.       \tag{2}
\]

For the narrow procedure take positive rational $e$ with
$16De^2\le1$. For the broader procedure take $0\le\theta<1/3$, and charge
its shell count as in the linked proof. A point with $F_e\ge B$, or
$F_\theta\ge B$, supplies the respective component-listing inequality.
The pure alternative requires $2d>B$.

At the final $Q$, compute the **actual** minima
$d_Q=\mu_Q(A)$, $h_Q=\mu_Q(\pi A)$. They dominate the variables in (1),
so refreshing them preserves the objective. This matters: the listing proofs
use $d_Q\le h_Q\le2d_Q$, which need not hold for arbitrary lower bounds
$d,h$. The upper inequality follows from $1+i\in\pi S$ and
$Q((1+i)x)=2Q(x)$. All candidate pairs retain original membership and
original energy; the pure child has its original restricted metric.

## Explicit localization and separation

Let $G_{00}$ be the first diagonal block of $G$. Scalar invariance gives
$G_{11}=G_{00}$ and $J^{\mathsf T}G_{00}J=G_{00}$. Compute positive
rational spectral bounds

\[
 g\le\lambda_{\min}(G),\qquad
 a\le\lambda_{\min}(G_{00}),\qquad
 u\ge\max(1,\|G_{00}\|_{\rm op}).
\]

Determinant and trace bounds supply these with polynomial bit height. Set

\[
 Q_\circ=\frac{g}{4u}G_{00},\quad
 \beta=\frac{ga}{4u},\quad \gamma=g/2,\quad
 d_\circ=h_\circ=\beta/4.                              \tag{3}
\]

Then $Q_\circ\succeq\beta I$ and
$G-\operatorname{diag}(Q_\circ,Q_\circ)\succeq\gamma I$.
For every nonzero integer coordinate vector $x$,

\[
                 Q_\circ[x]-d_\circ
                    \ge(3\beta/4)\|x\|^2,             \tag{4}
\]

and the same bound holds with $h_\circ$ on $\pi A$.

Every feasible $Q$ satisfies $0\preceq Q\preceq G_{00}$. Testing the
fixed vectors $e_1\in A$ and $\Pi e_1\in\pi A$ bounds $d,h$ above
by $u$ and $u\|\Pi e_1\|^2$. Thus the feasible tuples lie in an
explicit ball of radius $R=2^{\operatorname{poly}(D,H)}$, where $H$
is the current coefficient bit height. Eliminate the invariant linear
equations by rational linear algebra. All balls below are relative to this
linear space; its rational coordinate changes have polynomial bit height.

For a closed search body impose $Q\succeq\kappa I$, with $\kappa>0$
chosen from the margin below. First check this and the block PSD constraint
by exact rational PSD tests, returning a rational separating vector on
failure. Only then query ordinary exact SVP on $(A,Q)$ and $(\pi A,Q)$.
If a returned minimizer violates $d\le Q[x]$ or $h\le Q[x]$, that
inequality is a separating halfspace. Otherwise both infinite families in
(1) hold. No affine-CVP or shortest-vector-list oracle is used here.

These cuts have controlled height. On this body, minimizers have
$\|x\|^2\le u/\kappa$, or
$u\|\Pi e_1\|^2/\kappa$, respectively. Clear the rational Gram
denominator before an integral-only SVP call.

## Margins at an arbitrary cap

For any objective $F$ in (2), suppose a feasible tuple has
$F\ge B+\Delta$, with a supplied rational $\Delta>0$. Let $F_{\max}$
be the explicit upper bound from the preceding localization and choose

\[
 \nu=\min\left(\frac14,\frac{\Delta}{8(F_{\max}+1)}\right).
\]

Mix the full tuple with (3), using weight $\nu$ on (3). Its objective
is at least $B+7\Delta/8$; its block PSD slack is at least $\nu\gamma$.
By (4), every lattice inequality has slack at least
$(3\nu\beta/4)\|x\|^2$. Consequently perturbations satisfying

\[
 \|\delta Q\|_{\rm op},|\delta d|,|\delta h|\le\rho,
 \qquad
 \rho=\min\left(\frac{\nu\beta}{16},\frac{\nu\gamma}{4},
                         \frac{\Delta}{16},\frac1{64}\right)       \tag{5}
\]

remain feasible at target $B$. Here the coefficients of every objective
sum to at most two. Take $\kappa=\nu\beta/4$. Converting (5) to a ball
in the rational invariant coordinates changes its logarithmic radius only
by a polynomial-height term. Thus

\[
 \log(R/\rho)=\operatorname{poly}(D)
       \bigl(H+\log(2+B)+\log^+(1/\Delta)\bigr).          \tag{6}
\]

A reserve in the shell parameter supplies a known margin without assuming
one in a given certificate. If $e_0<e_1$ are admissible and some metric
passes $F_{e_0}\ge B$, its actual minima satisfy

\[
 F_{e_1}\ge B+\frac{e_1-e_0}{2+e_0}B.                  \tag{7}
\]

Likewise, $\theta_0<\theta_1<1/3$ gives

\[
 F_{\theta_1}\ge B+
                 \frac{\theta_1-\theta_0}{2(2+\theta_0)}B.         \tag{8}
\]

Indeed $h_Q\ge d_Q$ and
$d_Q\ge B/(2+\max(e_0,\theta_0))$ in the relevant case. The enlarged
parameter is the one charged in the eventual listing bound.

## An integral incumbent removes the condition-margin promise

Clear the parent energy grid and retain a verified nonzero incumbent of
integer energy $U\ge1$. If $U=1$, it is already minimal. Otherwise
search each program at target $U-1/2$, and search actual improvements
only through the original energy $U-1$.

Suppose **any** minorant passes one of the corresponding objectives at
$U$, including equality. Use its actual minima in the tuple, and set

\[
                         \nu=\frac1{8(U+1)}.             \tag{9}
\]

Its mixture with (3) has objective greater than $U-1/8$. Formula (5),
with the objective-radius term replaced by $1/64$, supplies an interior
ball at target $U-1/2$. Its logarithmic radius costs only polynomial
height, including $O(\log(U+1))$.

One can also express the rounding guarantee directly in Loewner order.
For $Q'=(1-\nu)Q_*+\nu Q_\circ$, any feasible rounding with
$Q''\succeq(1-\nu)Q'$ obeys

\[
 F(Q'')\ge(1-\nu)^2U>U-1/4,                            \tag{10}
\]

where $F(Q)$ uses actual minima. The objectives are concave,
Loewner-monotone and positively homogeneous. Operator error at most
$\nu^2\beta$ suffices for this lower comparison.

A found metric therefore covers every possible strict improvement, or
puts every such improvement in the pure child. Complete the corresponding
listing and original membership tests and compare with the incumbent.
The result is a global minimum: a smaller global minimum was included,
and if none exists the incumbent wins. If the metric search exhausts its
volume budget without finding a feasible tuple, report an unsupported cut,
not an SVP NO. The guarantee is that a certificate at $U$ forces the
relaxed search to succeed; not every input has such a certificate.

## Rounded ellipsoids and total bit cost

Use the rounded central-cut algorithm of
[Grötschel–Lovász–Schrijver, Theorem 3.2.1, printed pp. 87–89](https://www.zib.de/userpage/groetschel/pubnew/paper/groetschellovaszschrijver1988.pdf#page=99).
In $p$ invariant coordinates, choose a rational volume budget below
$(\rho/p)^p$. Their iteration bound is
$O(p^2[\log(2R)+\log(p/\rho)])$, and their binary rounding precision
is eight times the iteration bound. This is linear in the logarithmic
radius/height parameters, rather than an unrounded denominator recurrence.
Our oracle accepts only actual feasible tuples. Its exact cuts qualify
for their separation interface; the interior ball prevents the
small-enclosing-volume outcome when a promised certificate exists.

At one edge, all output metrics, witnesses, denominators and module
operations consequently have bit heights bounded by a polynomial in the
dimension times the old height and written margin/chart lengths. Construct
later charts by rational basis selection from current input columns and their
scalar rotations; arbitrarily tall additional charts must pay their written
cost. For the incumbent procedure the extra precision lengths are linear in
the current height, with polynomial dimension factors. More explicitly, with initial degree $n_0$, bounded
initial rank and $D_*=(r_0+\log_2 n_0)n_0$, direct bounded-precision
implementations give

\[
 H_{j+1}\le D_*^{\,c}(H_j+H_0+1),\qquad
 H_j\le D_*^{O(\log n_0)}(H_0+1).                       \tag{11}
\]

There are $O(\log n_0)$ degree halvings. Polynomially many ellipsoid
queries in each written node, together with quasipolynomial local
listing/verification bounds, therefore give quasipolynomial total work
in the **full original written input length** $S_{\rm in}$. This is not
a sharper bound polynomial in arbitrary metric height with only
$n_0^{O(\log^* n_0)}$ overhead.

Every separation call is itself an ordinary half-degree SVP instance.
The recursive bound includes all its modules and metrics, as well as
the final $d_Q,h_Q$, pure, tilt, prime-test and prefix calls. Successful
metric selection at a parent proves no affordability condition for its
query descendants. Use the actual near-shell counts in
[affordable cuts](AFFORDABLE_CONDUCTOR_CUTS.md), or the slightly larger-ball
counts in [general homogeneous listing](HOMOGENEOUS_SHELL_LISTING.md), at
every visited node. If these conditions fail, the general finite recursion
still pays its actual larger cost. Bounded-error SVP implementations must
allocate and amplify error across this entire charged tree.

For the native coefficient split the maximal minorant is the coefficient
metric itself, with $d_Q=1,h_Q=2$. Optimization reaches at most
$F_e=2+e$ or $F_\theta=2+\theta$. It does not resolve the dense
native instances with linearly growing minimum.

## Exact metric selection followed by mixed recovery

Here is a finite example where changing the relative row weights succeeds
and scaling the natural restriction fails. Take $n=16$, $m=8$,
$R=\mathbb Z[\zeta]$, $\eta=\zeta^2$, $S=\mathbb Z[\eta]$,
$\pi=1-\eta$, and
\[
 A_{12}=S^2+S\frac{e_1-e_2}{\pi},\qquad A=A_{12}\oplus S.
\]
In $A_{12}R\oplus R$, impose the original condition
\[
                x_2(19)=19x_1(19)\pmod {97}.
\]
The element $19$ has order $32$ modulo $97$. Denominators two are
invertible there. Each conductor projection is all of $A$, because
an integral constant in the other block can satisfy this one check.
Use the original invariant metric
\[
 q(x)=\|x_1\|^2+\|x_2\|^2+
              3\|x_3\|^2+32\|(1-\zeta)x_3\|^2,
 \qquad B=2.
\]
All norms here are coefficient norms in the indicated field.

The identity $\pi^{-1}=(1+\cdots+\eta^{m-1})/2$ shows that the
nonintegral coset of $A_{12}/S^2$ has $2m$ half-integral entries.
For $Q_s=\operatorname{diag}(s,s,1)$ it therefore costs at least
$ms/2=4s$. Moreover $\pi A_{12}$ consists exactly of integral
pairs whose two coefficient-sum parities agree; $\pi S$ has even
coefficient-sum parity. These descriptions follow either directly
from the generators or by the index computation $[A:\pi A]=8$.
For $0<s\le1$ they prove
\[
                    d_{Q_s}=s,\qquad h_{Q_s}=2s.
\]
A unit in the first row attains $d_{Q_s}$, and $e_1+e_2$ attains
$h_{Q_s}$; no nonzero integer point in $\pi A$ has only one unit
contribution.

The natural scalar restriction is $s\operatorname{diag}(1,1,67)$.
For the third-row all-ones word, $\|(1-\zeta)x_3\|^2=4$, so its
original energy is $3n+128=176$. The minorant inequality necessarily
requires
\[
                 67ns\le176,\qquad s\le11/67.
\]
This ray also has $d=s,h=2s$. Thus, with $e=1/32$,
its objective $(2+e)s$ is strictly less than $2$ everywhere it
could be feasible. This necessary PSD witness already proves failure;
no assertion that it characterizes the full feasible ray is needed.

In contrast, the entire affine slice $Q_s=\operatorname{diag}(s,s,1)$
is feasible precisely for $0<s\le1$. Its PSD certificate is
\[
 q(x)-Q_s(a)-Q_s(b)
   =(1-s)(\|x_1\|^2+\|x_2\|^2)
       +2\|x_3\|^2+32\|(1-\zeta)x_3\|^2.
\]
A first-row unit gives the converse restriction $s\le1$.
The exact minimizers above give the separating affine objective
$F_e=(2+e)s$, so its required cut is $s\ge64/65$.
Central half-interval cuts starting from $[0,3]$ reach
$s=255/256$ in eight centers: four PSD cuts, three minimizer cuts,
then acceptance. The implementation uses the central versions of
the separating cuts, not the known answer to select its centers.

Here $16rm e^2=3/8<1$. With $C=2-s$ and buffer $T=C+es$,
\[
                         T<\min(4s,2s,2).
\]
Consequently every nonzero lower point through the buffer is an
integral signed coordinate unit. There are exactly $48$ such points,
in three root orbits. The first two orbits share their nonzero class
modulo $\pi A$, since $e_1-e_2\in\pi A$.
The replay's cap oracle is exact: it scans this proved complete
catalogue, and every invariant tilt is at least $Q_s$, so omitted
points cannot meet the buffer. Ten finite cap queries recover the
three orbits. This is not an implementation of general lattice
enumeration or of the full ellipsoid oracle.

Checking the $3^2(2m)=144$ relative mixed representatives, with the
original congruence and original metric, recovers exactly
\[
                   (u,\zeta u,0),\qquad u\in\mu_{32}.
\]
These are all $32$ minima, each of energy two. For completeness,
a fractional block already costs at least four, and a nonzero
integer third row costs at least $3+32\cdot2=67$.
The latter bound uses that $(1-\zeta)v$ is nonzero with even
coefficient-sum parity. Thus every original point through two
is an integer signed word of weight at most two in the first rows.
A single unit cannot satisfy the check. Two units in one row
cannot cancel at a root of order $32$. Across the rows the check
forces the displayed relation $x_2=\zeta x_1$.
The two occupied exponents have opposite parity, so there is
no pure point through two.

The standard-library replay independently checks all $2048$ such
physical small-ball words, verifies the module indices and residue
classes, and agrees with the recovered set.
[Exact affine-slice and mixed-recovery replay](../code/experiments/conductor_metric_cut.py)

## A cut across several tower levels using adjacent coordinates

One can keep the compatibility between halves across several levels and still return to the original ring rank. Let $t\ge2$ be a power of two dividing the field degree $n$, and put $\eta=\zeta^t$, $E=\mathbb Q(\eta)$. In a field basis write
$$
             x=\sum_{j=0}^{t-1}\zeta^j c_j,\qquad
             z_j=c_j+c_{j-1},\qquad c_{-1}=\eta c_{t-1}.
$$
Scalar rotation gives a common projected $O_E$-lattice $A$ for the $c_j$. The $z_j$ are the coordinates of $(1+\zeta)x$. Look for positive $\eta$-invariant forms $D,W$ on $A$ satisfying
$$
                q(x)\ \ge\ \sum_j D(c_j)+\sum_j W(z_j)
                  \tag{12}
$$
on the whole rational vector space. Let $d=\mu_D(A)$ and $w=\mu_W(A)$. If the support of $(c_j)$ is nonempty and proper in the cycle, at least two edges join an occupied slot to an empty slot. These give two nonzero $z_j$, including at the twisted boundary. With at least two occupied slots this costs at least $2d+2w$. If all slots are occupied, some $z_j$ is nonzero: the contrary would give $c_0=\eta c_0$, and $\eta\ne1$. Full support thus costs at least $td+w$.

Take a verified incumbent with energy $B$ on the integral grid. Obtain one, if necessary, by exact SVP in the saturated first-axis intersection, with its original metric. The other axes are its scalar rotations. The test
$$
                      \min(2d+2w,\;td+w)\ge B                \tag{13}
$$
puts every strict improvement in the first axis up to rotation. Return the shorter of the incumbent and the best axis vector. An incumbent off the axes can itself win by equality in (13). This is a rank-preserving search at field degree $n/t$. It keeps the full original lattice membership, including gluing between all $t$ slots.

Both forms in (12) can be selected from the input. In bases of the projections, write (12) as the PSD constraint
$$
        I_t\otimes D+Z^{\mathsf T}(I_t\otimes W)Z\preceq G,
$$
where $Z$ is the displayed adjacent-sum map. Append the two linear inequalities from (13) to the minimum-separation program (1), using ordinary homogeneous SVP on $(A,D)$ and $(A,W)$. A strictly feasible baseline for the metric and lattice constraints is a sufficiently small rational multiple of the same positive invariant form in both slots, with smaller positive scalar lower bounds. It can be constructed from a diagonal block of $G$ using rational spectral bounds for $G$ and $Z$. Each variable matrix has a polynomial-bit outer bound: $D$ is bounded by a diagonal block and $W$ is bounded by testing a vector supported in one slot. The PSD slack lost under perturbation is at most $(1+\|Z\|^2)$ times the metric perturbation, and the gate slack lost is at most $\max(4,t+1)$ times the scalar perturbation. Including these factors in (5) preserves the polynomial logarithmic radius. As in (9), a certificate at $B$ gives an interior ball at $B-1/2$. At that target, integer energies still put every strict improvement on an axis.

One may try all dyadic $t$ up to $n$ by interleaving the searches. Each separation call and the axis solve have the **same ring rank** as the parent. If every required call has a successful jump in this menu down to bounded degree, the number of levels is at most $\log_2 n$. The per-node separation and menu costs and the height recursion (11) give quasipolynomial total work in the written input. This includes the calls made to select both forms. Existence of a successful sequence on arbitrary inputs remains open.

The usual split-prime presentation gives a direct test of this limitation. Its projected $A$ is the whole lower ring for every $t\ge2$: another slot can cancel any prescribed value at the split prime. Apply (12) in the rational span to the word with $1$ in slot zero and zeros elsewhere. The coefficient metric gives $D(1)+2W(1)\le1$, hence $2d+2w\le2$. Increasing the jump length alone therefore cannot certify a dense split-prime minimum in this chart.

For an exact family, start from any invariant $O_E$-module $U$ with metric $Q_U$ and minimum $d_U$. Extend scalars by a dyadic $t\ge4$. On the free sum of $t$ copies of $U$ with the twisted scalar shift, take $q$ equal to the right side of (12) with $D=Q_U$ and $W=2Q_U$. The axis minimum is $5d_U$. Both bounds in (13) are at least $6d_U$, so one exact search in $U$ recovers the parent minimum. This also permits a tower with a difficult lower input. For the coefficient ring this metric is $\|(2+\zeta)y\|^2=\|y\|^2+2\|(1+\zeta)y\|^2$. A second verification with blocks of four deletes only their boundary edges. Every nonzero four-slot block costs at least $3d_U$: a nonzero internal sum contributes $2d_U$, and if all three sums vanish there are four occupied slots. Two nonzero halves therefore exceed the axis incumbent. The replay checks the boundary signs, the block minima and the exact degree-eight shell. [Block grouping replay](../code/experiments/conductor_block_grouping.py)

On this scalar extension there is also a direct map for every nonzero input word. More generally take $D=aQ_U$, $W=bQ_U$ with $a>0$ and $0\le b\le(t-1)a$. Among the nonzero $c_j,z_j$, choose a row $u$ of least $Q_U$-energy. For proper support the word contains at least one nonzero coordinate and two nonzero edge rows. For full support it contains $t$ nonzero coordinates and at least one edge row. Its energy is therefore at least $(a+2b)Q_U(u)$ in either case. Putting $u$ alone on the first axis attains exactly this value and is valid in the extended module. Consequently the minimum is $(a+2b)\mu(U)$, with one lower-field SVP call. The direct map uses the independent slots of this family; (13) is the version that also respects arbitrary original membership conditions.
