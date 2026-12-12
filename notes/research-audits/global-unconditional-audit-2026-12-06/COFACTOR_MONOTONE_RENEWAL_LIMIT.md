# Cofactor-monotone renewal can miss a minimum

For every dyadic degree \(n\ge16\) and every \(\eta>0\), there is a
positive rational root-invariant metric on
\(R_n=\mathbb Z[\zeta_{2n}]\), with fraction field \(K_n\), squared
minimum \(\mu\), and a unit
incumbent \(u\) such that
\[
 \mu<q(u)<\min\{(1+\eta)\mu,2\mu\},\qquad
 q(u)=\min_{v\in R_n^\times}q(v).                       \tag{1}
\]
The root rotations of \(u\) form a full ordinary lattice basis. Its
cofactor index is one, whereas every minimum \(f\) satisfies
\[
                  [R_n:R_nf]=|N_{K_n/\mathbb Q}f|
                                  \ge2^{n/16}.          \tag{2}
\]
At the saved endpoint used below, the index in (2) is exactly
\(2^{n/16}\); the arbitrarily small-gap metrics need only the inequality.

Consequently, a renewal rule requiring cofactor norm never to increase
cannot reach a minimum from this incumbent, even when it may optimize
over the entire unit group. A rule accepting only a fixed
dimension-dependent fractional energy improvement also need not make
any update. This concerns those rules, not arbitrary additive renewals,
tensor contractions, or exact small-gap comparisons. A known
16-dimensional stride section solves this particular family.

## Antecedents and the additional consequence

[Primal-dual transference traps](../../ARAKELOV_TRANSFERENCE_TRAPS.md#exact-check-in-degree-16)
already supplies a positive rational degree-16 metric whose entire
minimum shell consists of nonunits of absolute field norm two, while
its next shell consists of units. Its separate main result concerns
local minima of a primal-dual archimedean potential. We use the saved
rational metric and shell result here; we do not rerun or recompute it.

[Lehmer metric walls](../dyadic-single-row/LEHMER_METRIC_WALLS.md)
already uses finite rational energy envelopes, exact crossings, and
orthogonal extension of a fixed-degree metric to larger dyadic fields.
[Circular-unit descent](../dyadic-single-row/CIRCULAR_UNIT_DESCENT.md)
tests monotone elementary-unit directions; the incumbent in (1) is
stronger, being optimal over **all** units.

The additional consequence is the combination of a unit/nonunit
crossing with its cofactor-index jump: a complete, nearly optimal
unit-orbit basis can still require an index increase and an arbitrarily
small final energy improvement. This is not a new construction of the
degree-16 arithmetic example or a lower bound for general SVP.

## A rational unit/nonunit crossing

Put \(K_0=\mathbb Q(\zeta_{32})\) and
\(R_0=\mathbb Z[\zeta_{32}]\). Pull the saved principal-ideal metric
back to \(R_0\) through its supplied generator, and denote its rational
Gram by \(G_1\). Let \(G_0=I_{16}\), and set
\[
 G_t=(1-t)G_0+tG_1,\qquad q_t(x)=x^{\mathsf T}G_tx,
                         \qquad0\le t\le1.              \tag{3}
\]
Every \(G_t\) is positive and is preserved by multiplication by
\(\zeta_{32}\). It is rational when \(t\) is rational.
Define the two positive attained minima
\[
 U(t)=\min_{x\in R_0^\times}q_t(x),\qquad
 V(t)=\min_{0\ne x\in R_0\setminus R_0^\times}q_t(x).    \tag{4}
\]
At zero, \(U(0)=1\) and \(V(0)\ge2\): every coefficient word of
energy one is a signed monomial and hence a unit. The saved endpoint
gives \(V(1)<U(1)<2V(1)\). The last inequality follows also directly
from its saved adjacent shell bounds, approximately \(1.80038\) and
\(1.80105\) after a common normalization. Those figures are antecedent
data, not a new numerical evaluation.

Both minima in (4) are envelopes of a fixed finite set of affine
functions of \(t\). Indeed choose a positive rational
\(c\le\min(1,\lambda_{\min}(G_1))\). Then \(G_t\succeq cI\)
uniformly. The fixed candidates \(1\) and \(2\) bound both minima
above by a constant rational \(M\), for instance
\(M=4\max\{1,q_1(1)\}\). Every possible winner has
\(\|x\|_2^2\le M/c\), leaving finitely many original integer words.
Each such word has rational affine energy under (3).

The open set \(\{t:V(t)<U(t)\}\) has a component containing the
endpoint. Its left endpoint \(t_0\) is rational, lies strictly between
zero and one, and satisfies \(U(t_0)=V(t_0)>0\). Rationality follows
from the finitely many rational affine pieces. On a sufficiently small
interval immediately to its right, \(V<U\), and continuity gives
\[
                       \frac{U(t)}{V(t)}\longrightarrow1
                                  \quad(t\downarrow t_0).              \tag{5}
\]
Choose rational \(t>t_0\) close enough that this ratio is below both
\(1+\eta\) and two. Then every global minimum is a nonunit, while a
unit attaining \(U(t)\) satisfies (1) in degree 16.

There is no numerical-height iteration in this existence argument.
After restricting to one fixed right-hand chamber, its two envelopes
are affine with fixed rational coefficients. Parameters
\(t=t_0+2^{-k}\) therefore give the requested gap with
\(k=O(1+\log^+(1/\eta))\). Their metric bit lengths obey the same
bound, plus the fixed saved endpoint length. An attaining unit can be
chosen from the fixed finite candidate set. Multiplying the entire
Gram by a common denominator makes it integral without changing the
ratios, unit status, or cofactor indices.

## Extension and all shortest cofactor indices

Write \(n=16s\), with \(s\) a power of two, put
\(\zeta=\zeta_{2n}\), and identify \(\zeta^s\) with \(\zeta_{32}\).
The integral direct sum
\[
                  R_n=\bigoplus_{j=0}^{s-1}\zeta^jR_0                  \tag{6}
\]
is the ordinary power basis regrouped into residue classes modulo
\(s\). Extend the chosen base metric by
\[
 q_{n,t}\!\left(\sum_{j=0}^{s-1}\zeta^jx_j\right)
                         =\sum_{j=0}^{s-1}q_t(x_j).       \tag{7}
\]
This is a positive rational metric of polynomial written size in
\(n\) and the base metric height. Multiplication by \(\zeta\) permutes
the blocks, and the last block returns to the first multiplied by
\(\zeta_{32}\). Thus (7) is preserved by the full original marking.

Let \(\mu=V(t)\). Each nonzero block has energy at least \(\mu\),
so every global minimum has exactly one occupied block and is
\(\zeta^jf\) for a base minimum \(f\). Such an \(f\) is a nonunit.
The absolute norm identity gives
\[
 |N_{K_n/\mathbb Q}(\zeta^jf)|
       =|N_{K_0/\mathbb Q}f|^s\ge2^s,                  \tag{8}
\]
proving (2) for **every** minimum, not just one selected orbit.
At the saved endpoint \(t=1\), every base minimum has absolute norm
two, so equality holds in (8). This exact endpoint statement does not
assert that the same norm remains two at every crossing-side metric.

The best-unit energy in the larger field is exactly \(U(t)\).
A base best unit supplies the upper bound. Any word with at least two
occupied blocks costs at least \(2\mu>U(t)\). A unit occupying one
block has the form \(\zeta^jv\), and its norm is one only if
\(|N_{K_0/\mathbb Q}v|=1\), equivalently \(v\in R_0^\times\).
It therefore costs at least \(U(t)\). This also checks that newly
available higher-field units do not evade (1).

Choose the incumbent to be a base best unit \(u\). Multiplication by
\(u\) is an integral automorphism of \(R_n\), so
\(u,\zeta u,\ldots,\zeta^{n-1}u\) form a unimodular ordinary basis.
All its columns have energy \(U(t)\), arbitrarily close to \(\mu\).
The failure below is therefore compatible with a full short generating
frame; it does not depend on a long or nonprimitive initial word.

## Which renewal rules this excludes

For a nonzero word \(x\in R_n\), its cofactor is the integral principal
ideal \((x)\), and its norm is \([R_n:R_nx]\). Starting from \(u\),
a sequence that never increases this norm remains at index one and
therefore remains inside the unit group. None of those words has
energy below \(U(t)\). This conclusion allows the strongest possible
unit correction, not merely a fixed circular dictionary. It applies
to a rule imposing this restriction on every maintained candidate;
retaining separate higher-index exploratory states is outside its
scope.

For any prescribed \(0<\varepsilon(n)<1\), choose
\(\eta<\varepsilon(n)/(1-\varepsilon(n))\). Equation (1) implies
\[
                         (1-\varepsilon(n))q(u)<\mu.      \tag{9}
\]
No nonzero word can meet an acceptance rule requiring that fractional
improvement, although \(u\) is not shortest. This concerns exact
termination near the minimum. It does not preclude halving while the
incumbent is above \(2\mu\), or exact comparisons of smaller gaps.
Those comparisons still have ordinary polynomial bit cost in the
written rational metric.

In particular, a potential that first insists on nonincreasing
cofactor norm cannot be justified by the minimum's upper cofactor
bound alone. The upper bound is not a monotonicity theorem. The
[signed multiplier supplier](SIGNED_MULTIPLIER_IDEAL_COMPRESSION.md)
prices the actual ideal states in its supplied family; it makes no
such monotonicity claim. The
[saturation-index stabilization](SATURATION_INDEX_STABILIZATION.md)
likewise states only its triggered/local conclusion, not exact global
termination.

## A fixed-stride repair and remaining scope

This family has a small, explicit repair. Starting from the chosen
base unit \(u\), use the 16 rotations with offsets
\[
                         0,s,2s,\ldots,15s.
\]
Their rational span is \(K_0\), because \(u\in K_0^\times\); its
intersection with \(R_n\) is exactly \(R_0\). Moreover these rotations
are already an integral basis of that intersection, since \(u\) is a
base unit. Exact SVP in this 16-dimensional section returns a global
minimum of (7), including an arbitrarily small improvement. Normal
forms and fixed-dimensional exact SVP have polynomial cost in the
original written metric and dimension. The section has saturation
index one, so a saturation-index trigger alone would not request this
improvement.

No lower bound is claimed against nonmonotone renewals, simultaneous
multiplier choices, small-block searches, or sparse-leaf/full-support
tensor methods. The family specifically has fixed-degree ancestry and
an affordable readout. It shows why cofactor descent or a fixed energy
decrement cannot by itself serve as a universal exactness proof; it
does not show that a general renewal algorithm requires many steps.

## Review and execution status

The root, Socratic peer, and proof auditor independently checked the
unit/nonunit crossing argument before writing. The extension follows
the explicitly displayed integral decomposition (6). Full saved-text reviews
by the root and proof auditor passed.

Only this analytic note was created. No mathematical executable,
import, fixture, numerical evaluation, historical replay, or frozen
artifact was run or changed. All references to degree-16 shell values
are to the previously saved antecedent.
