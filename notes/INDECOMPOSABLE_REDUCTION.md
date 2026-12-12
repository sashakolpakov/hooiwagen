The released orthogonal-decomposition algorithm supplies an exact
preprocessing reduction for the full target, including bases with no
visible coefficient split. The remaining inputs may be assumed
indecomposable as ordinary integral lattices. They are not yet solved.

Let \(n\) be a power of two, let \(L\) have module rank \(r\), and let
\(J^n=-I\) act integrally and isometrically. Theorem 31.1 of
[the pinned primary source](https://github.com/anthropics/formal-math/tree/487d55985d80f85f6b749248c513ec43eae38336/lattices)
computes the indecomposable orthogonal decomposition in quasipolynomial
quantum time. Write
\[
L=C_1\perp\cdots\perp C_s.
\tag{1}
\]
Uniqueness up to ordering implies that \(J\) permutes the summands.
Since \(-I\) fixes each summand, the permutation has order dividing \(n\).
For each orbit \(\mathcal O\), choose a representative \(C_{\mathcal O}\)
and let \(d_{\mathcal O}\mid n\) be the orbit length, a power of two.
Put
\[
n_{\mathcal O}=n/d_{\mathcal O},\qquad
J_{\mathcal O}=J^{d_{\mathcal O}}|_{C_{\mathcal O}}.
\]
Then \(J_{\mathcal O}^{n_{\mathcal O}}=-I\).
Irreducibility of \(X^{n_{\mathcal O}}+1\) over \(\mathbb Q\) gives
\[
\operatorname{rank}_{\mathbb Z}C_{\mathcal O}
 =r_{\mathcal O}n_{\mathcal O},\quad r_{\mathcal O}\ge1,\qquad
\boxed{\ \sum_{\mathcal O}r_{\mathcal O}=r,\quad
               \#\{\mathcal O\}\le r.\ }
\tag{2}
\]
Thus every residual input has ring rank at most \(r\), without a freeness
assumption. Its integral Gram matrix and action are obtained by
restricting the metric and \(J^{d_{\mathcal O}}\) to a summand basis.
After (1), these are polynomial-time rational/integer matrix operations.

**Exact SVP.** Orthogonality and positivity give
\[
\lambda_1(L)^2=\min_{\mathcal O}\lambda_1(C_{\mathcal O})^2.
\tag{3}
\]
A shortest vector has one nonzero component, and summands in the same
orbit are isometric. Embed the answer from the best representative back
in \(L\). A quasipolynomial solver for indecomposable inputs of bounded
module rank would therefore solve every original input, with at most
\(r\) calls after quasipolynomial preprocessing. The reverse reduction
is inclusion of the subclass. This preserves the full exact objective.

**The primitive decoder.** Using \(J^i\), identify one orbit with
\(C_{\mathcal O}^{d_{\mathcal O}}\). The scalar action becomes
\[
(x_0,\ldots,x_{d-1})
 \longmapsto(J_{\mathcal O}x_{d-1},x_0,\ldots,x_{d-2}).
\]
Summing coordinates gives the integral residue identification
\[
L/(1-J)L\simeq\bigoplus_{\mathcal O}
 C_{\mathcal O}/(1-J_{\mathcal O})C_{\mathcal O}.
\tag{4}
\]
The kernel calculation is the explicit elimination in
[BOUNDED_SCALAR_LIFT.md](BOUNDED_SCALAR_LIFT.md), on each orbit.

For \(n\ge2\), assume
\(\mu=\lambda_1((1-J)L)^2>B\). Since
\(\mu\le2\lambda_1(L)^2\), a point of energy at most \(B\) has one
nonzero component. A nonzero target residue in (4) supported on more
than one orbit has no such point. Otherwise reduce to the same
primitive task on the single supported representative. Its kernel
promise holds, because
\[
(1-J_{\mathcal O})C_{\mathcal O}
 =(1-J)(1+J+\cdots+J^{d_{\mathcal O}-1})C_{\mathcal O}
 \subseteq(1-J)L.
\tag{5}
\]
Embedding its returned point gives the required residue by (4).
If \(n_{\mathcal O}=1\), its integer dimension is
\(r_{\mathcal O}\le r\), so fixed-dimension exact CVP handles this base
case. No equality of kernel minima across that last conductor-two
edge is needed.

Thus the sufficient promised decoder also reduces to indecomposable
inputs without rank growth. A scalar lift that hides copies in an
arbitrary basis is removed by this preprocessing; the residual
indecomposable case still requires a decoder.

**The nonfree example is a residual case.** There is a short independent
certificate that the degree-32 minimum-three example is indecomposable.
Take its original checked norm-three vector \(v\) and the independently
recovered norm-three vector \(w\). The 64 vectors
\[
v,Jv,\ldots,J^{31}v,\quad w,Jw,\ldots,J^{31}w
\]
have a connected graph of nonzero pairings. The first 32 span the
rational space: their coordinate determinant is \(-37249\ne0\).

In any orthogonal decomposition an energy-three vector lies in one
component: two nonzero components would have energy at least six,
because the checked lattice minimum is three. Nonzero pairings put
the joined vectors in the same component. Connectivity puts all 64 in
one component; spanning excludes any other component.

[nonfree_indecomposable.py](../code/experiments/nonfree_indecomposable.py) replays
the exact minimum certificate, verifies the determinant and records 63
integer-pairing edges of a spanning tree. It uses no PARI, assumed class
number or floating-point pruning. These are mathematical and
computational certificates, not a new Lean construction of the full
reduction. The released decomposition theorem is included in the completed
local [248-theorem Lean audit](../references/published_audit.json).
The newer [relative determinant formulation](TRACE_NORM_LIFT.md) supplies
its kernel gap directly from the scalar action, so that reduction itself
does not require this indecomposable preprocessing.
