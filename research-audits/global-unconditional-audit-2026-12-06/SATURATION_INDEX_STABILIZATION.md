# Stabilizing every small orbit-section index

Starting from the published approximate-short-vector output, deterministic
quasipolynomial postprocessing can make an actual incumbent satisfy every
small-orbit saturation-index inequality that is necessary for a shortest
word. The number of updates is independent of the numerical energy grade
and of the original coefficient height. A stronger version makes the
incumbent nearly optimal in every tested saturated section. Neither
conclusion gives an improved global approximation factor.

The earlier [classical sparse-binomial search](../dyadic-single-row/CLASSICAL_BINOMIAL_PIVOT.md)
already computes these saturated sections, performs half-cost interventions,
and bounds their indices. [Collective lane content](../../COLLECTIVE_LANE_CONTENT.md)
also uses Hermite bounds and exact low-dimensional saturated SVP as a
state-pruning operation. The refinement here is the **integer gap in the
squared index**: it prices iteration all the way to the stated necessary
index bounds, including improvements much smaller than a factor of two.
Saturation, small-dimensional SVP, and local-reduction iteration are prior
operations, not new primitives.

## Input and exact section acquisition

Use original integer coordinates \(L=\mathbb Z^D\), with positive rational
Gram matrix \(G\), \(q(x)=x^TGx\), and an integral isometry \(J\) whose
minimal polynomial is \(X^n+1\), for dyadic \(n\ge2\). Write \(D=rn\) and

\[
 \mu=\min_{0\ne x\in L}q(x).
\]

The module over \(K=\mathbb Q[J]\) may be nonfree over its maximal order.
All operations below use the original integer lattice and require no
free module chart. Let a successful source acquisition provide an actual
nonzero incumbent \(x_0\) and a known dimension-dependent \(c_D\ge1\) with

\[
 B_0=q(x_0),\qquad \mu\le B_0\le c_D^2\mu.                 \tag{1}
\]

The [published approximation interface](../../PUBLISHED_BOUNDARY.md)
supplies such a source with \(c_D=D^{O(1)}\) at the stated fixed-rank
quasipolynomial quantum cost. That cost and any reported source failure
remain separate. The following postprocessing is deterministic and exact.
It does not use the unknown value \(\mu\).

Fix \(1\le s\le n\). For the current nonzero incumbent \(x\), scan every
nonempty \(P\subseteq\{0,\ldots,n-1\}\) with \(j=|P|\le s\). Set

\[
 C_P(x)=(J^a x)_{a\in P},\qquad
 U_P(x)=C_P(x)\mathbb Z^j,\qquad
 V_P(x)=L\cap\operatorname{span}_{\mathbb Q}C_P(x),\qquad
 I_P(x)=[V_P(x):U_P(x)].                                  \tag{2}
\]

The columns are independent: multiplication by a nonzero module vector
embeds \(K\) into its \(K\)-line, and the selected powers are part of the
power basis of \(K\). Smith or Hermite normal forms acquire the saturation,
its original-coordinate basis, and the positive integer index exactly.
Restrict the **original** Gram \(G\) to that acquired basis. Exact ordinary
SVP in rank \(j\) costs \(2^{O(j^2)}\operatorname{poly}(\beta)\), a
conservative bound sufficient here; this is the same charged rational-Gram
operation used in the earlier sparse-binomial search. Every returned word
is lifted to original coordinates and its energy is checked there.

## The discrete index gap forces a uniform improvement

Determinants in this section denote Euclidean covolumes. Isometry,
Hadamard, and the Hermite bound \(\gamma_j\le j\) give

\[
 \det U_P\le q(x)^{j/2},\qquad
 \lambda_1(V_P)^2
 \le j(\det V_P)^{2/j}
 \le \left(\frac{j^j}{I_P^2}\right)^{1/j}q(x).             \tag{3}
\]

In particular every shortest word satisfies \(I_P^2\le j^j\). If an
incumbent violates this inequality, integrality gives

\[
 I_P^2\ge j^j+1.
\]

For \(0\le a\le1\), concavity gives

\[
 (1-a)^{1/j}\le1-a/j.
\]

Consequently exact SVP in that section returns \(0\ne y\in L\) satisfying

\[
 q(y)\le\left(1-\frac{1}{j(j^j+1)}\right)q(x)
       \le(1-\varepsilon_s)q(x),\qquad
 \varepsilon_s=\frac{1}{s(s^s+1)}.                       \tag{4}
\]

The gap is in \(I_P^2\), not in the rational energy. No lower bound on
the spacing of the values of \(q\) is being assumed.

The index-triggered algorithm scans until it finds \(I_P^2>j^j\), replaces
\(x\) by an exact shortest word of that section, and restarts the entire
scan. An update is permitted only on this trigger, or after separately
checking the progress inequality in (4). In particular an arbitrarily
small strict energy improvement is not enough to invoke the iteration
bound. If the full scan has no trigger, output \(x\) and its complete
index scan.

Let \(h=\lceil\log_2 c_D\rceil\), acquired by rational comparisons with
powers of two, and put

\[
 K_s=2s(s^s+1)h.                                         \tag{5}
\]

If \(c_D=1\), the initial word is already shortest and no trigger exists.
Otherwise after \(k\) updates,

\[
 \mu\le q(x_k)\le(1-\varepsilon_s)^kB_0
                   \le e^{-k\varepsilon_s}c_D^2\mu.
\]

Since \(\log c_D\le h\log2<h\), \(K_s\) updates would contradict this
inequality. Thus (5) is a safe integer cap on the number of updates;
there are at most \(K_s+1\) full or interrupted scans. The final word
satisfies

\[
 I_P(x)^2\le |P|^{|P|}
 \quad\text{for every nonempty }P\subseteq\{0,\ldots,n-1\},\ |P|\le s.
                                                                  \tag{6}
\]

These are verifiable arithmetic conclusions. A final complete scan can
retain integer normal-form certificates for each \(C_P(x)\): its rank,
saturated original-coordinate basis, and index. Unimodular-transform and
matrix identities verify them with the same polynomial-bit overhead.
No global emptiness or optimality assertion is included in this output.

## Cost, original heights, and a stronger local conclusion

There are at most \(n^{O(s)}\) tested subsets per scan. The number of
updates is \(\exp O(s\log(s+1))\,O(\log(c_D+1))\). For polynomial
dimension-dependent \(c_D\), the total deterministic post-source cost is

\[
 D^{O(s)}2^{O(s^2+s\log(s+1))}\operatorname{poly}(\beta).  \tag{7}
\]

Here \(\beta\) charges the original written \(G,J\) and the source word
\(x_0\). Their imported acquisition and output bit sizes are charged
separately before applying (7). The exponent on \(\beta\) is fixed.
For polylogarithmic \(s\), (7) is quasipolynomial in dimension.

Repeated arithmetic does not compound coordinate heights. Every
incumbent and every accepted section word stays in the original ball
through \(B_0\), so for every original coordinate \(i\),

\[
 |x_i|^2\le B_0(G^{-1})_{ii}.                            \tag{8}
\]

The logarithms of these bounds have polynomial written size. Form each
new \(C_P(x)\) from the original \(J\) and current original word, acquire
its saturation afresh, and restrict the original \(G\). Standard integer
normal-form and rational-matrix bit bounds then price each section by a
fixed polynomial in original written length and dimension; no succession
of nested coordinate changes is treated as cost-free. This also handles
arbitrary metric conditioning and nonfree marked modules.

At the same asymptotic cost, run exact SVP in **every** tested section
and update whenever

\[
 \lambda_1(V_P(x))^2\le(1-\varepsilon_s)q(x).
\]

The same cap (5) applies, and a terminal complete scan certifies

\[
 (1-\varepsilon_s)q(x)<\lambda_1(V_P(x))^2\le q(x)
 \quad(1\le |P|\le s).                                  \tag{9}
\]

The upper bound holds because a tested section contains a rotation of
\(x\). Equation (3) shows that (9) implies (6). This is local near-optimality
in the specified sections, not near-optimality in the whole lattice.

## Every proper section can already be optimal far above the minimum

Take the canonical coefficient lattice

\[
 L=\mathcal O_{\mathbb Q(\zeta_{2n})}
   =\bigoplus_{i=0}^{n-1}\mathbb Z\zeta^i,\qquad
 q\left(\sum_i a_i\zeta^i\right)=\sum_i a_i^2,
 \qquad x=1+A\zeta,
                                                                  \tag{10}
\]

where \(n\ge2\) is dyadic and \(A\ge1\) is an integer. The original
minimum is \(1\), while \(q(x)=A^2+1\).

For every nonempty **proper** \(P\subsetneq\{0,\ldots,n-1\}\),

\[
 V_P(x)=U_P(x),\qquad I_P(x)=1,\qquad
 \lambda_1(V_P(x))^2=A^2+1.                              \tag{11}
\]

To prove primitivity, write a rational point of the section as

\[
 y=x a,\qquad a=\sum_{i=0}^{n-1}a_i\zeta^i,
 \qquad a_i=0\quad(i\notin P).
\]

If \(y\in L\), its integral coefficients obey

\[
 b_i=a_i+A a_{i-1}\quad(1\le i<n),\qquad
 b_0=a_0-Aa_{n-1}.
\]

Start at any missing coefficient \(a_k=0\) and propagate forward around
the signed cycle. Each next \(a_i\) is integral, including the wrap via
\(a_0=b_0+Aa_{n-1}\). Thus all \(a_i\) are integral, proving \(V_P=U_P\).

For every nonzero integral \(a\), the coefficient inner product gives

\[
 q((1+A\zeta)a)
    =(A-1)^2q(a)+Aq((1+\zeta)a).                         \tag{12}
\]

The second term uses a nonzero integral vector: \(1+\zeta\ne0\), and
the field has no zero divisors. Its coefficient sum is even modulo \(2\),
so its squared coefficient norm is a positive even integer, at least
\(2\). Also \(q(a)\ge1\). Therefore (12) is at least
\((A-1)^2+2A=A^2+1\), attained by any single allowed monomial \(a=\zeta^k\).
This proves (11). For the full \(n\)-element subset the saturation is all
of \(L\), and the index is \(1+A^n\); its exact SVP of course finds energy
\(1\).

For dyadic \(n\ge32\), choose \(A=n/16\). Then the incumbent has length
\(\Theta(n)\) although the original minimum length is \(1\). Its full
rotation frame is a legal output under the published approximation
guarantee on this unary input: all successive minima and normalized
determinants of the coefficient cube are \(1\), while

\[
 \sqrt{1+(n/16)^2}\le n/8
       <\Phi_n=\frac{(\sqrt n+7)^2}{2\pi}.
\]

The primitive words \(J^a x\) are independent. This says the guarantee
**allows** the frame; it does not say that any particular approximation
implementation returns it. Every stabilization with \(s<n\), including
the stronger loop (9), leaves this incumbent unchanged. The example is
unary, free, and canonically metrized; no nonprincipal ideal or metric
conditioning is needed.

## Existing ways to escape this example

The example limits the incumbent-only orbit sections, not the available
global algorithms or compact tensors. Three explicit repairs remain.

* The sparse-binomial family already contains
  \(x/(1+A\zeta)=1\). Its denominator has two sites and its numerator one.
  The cited classical sparse-binomial algorithm prices acquisition of
  such denominators; the section-stabilization proof does not replace it.
* In the displayed coefficient chart, the orbit frame matrix is
  \(M=I+A J\). For \(A\ge2\), every entry of its inverse has absolute
  value at most \(A^{n-1}/(1+A^n)<1/2\). Centering each original basis
  vector modulo this frame by coefficient rounding therefore leaves
  that basis vector itself as the remainder. The existing full-primal
  completion operation immediately adds all canonical axes here.
  This statement is about that coefficient chart, not about arbitrary
  coordinate rounding in an unpriced hidden chart. See the full-generator
  preparations in [adaptive agreement search](../../ADAPTIVE_AGREEMENT_SEARCH.md)
  and [relevant agreement closure](../../RELEVANT_AGREEMENT_CLOSURE.md).
* There is also a compact product identity, with \(n=2^k\):
  \[
  (1+A\zeta)^{-1}
   =\frac{\displaystyle\prod_{b=0}^{k-1}
                  \bigl(1+(-A\zeta)^{2^b}\bigr)}{1+A^n}.
                                                               \tag{13}
  \]
  It is the identity
  \((1-t)\prod_{b<k}(1+t^{2^b})=1-t^n\), with \(t=-A\zeta\).
  It has \(O(\log n)\) binomial factors and total coefficient bit length
  \(O(n\log(A+1))\). Applying this rational operator to the specified
  incumbent gives the actual integral word \(1\). The operator itself
  is **not** asserted to preserve all of \(L\); the denominator
  \(1+A^n\) is explicit and original-word integrality must be checked.

The product repair retains full support compactly. Nothing in (11)
rules out such a representation or its exact contraction on this family.
These repairs are antecedents and explicit scope checks, not a new claim
that one of them always reaches a minimum on arbitrary input.

## What stabilization does and does not finish

The postprocessing proves (6), or optionally (9), on every input with a
successful source satisfying (1). Its stopping and bit-cost guarantees
are uniform. It uses neither a numerical energy-grade loop nor an
assumption that small index implies a cheap integer fiber.

All updates remain in the original \(K\)-line \(Kx_0\). For module rank
greater than one, that line need not contain a parent minimum. Even in
rank one, (11) disproves a global-quality conclusion from the terminal
tests. The output may retain the starting approximation scale.

Full-generator relevant-vector closure already proves eventual global
completion with a polynomial bound on the length of some derivation;
its known exhaustive selection cost can exceed quasipolynomial time.
The new index-gap bound neither prices that selection nor bounds the
contraction of all compatible tensor histories. It is an exact uniform
stabilization operation alongside those still-open readout questions.

## Review and execution status

The root, Socratic peer, and proof auditor independently checked the
integer-gap descent and original-height argument before writing. The
root and proof auditor also independently checked the signed-binomial
counterfamily and its stated repairs. Full saved-text review by the root,
as-of auditor, and proof auditor passed without mathematical corrections.
No mathematical executable, import, experiment, historical replay, or
frozen artifact was run or changed. The audit index, useful-tricks ledger,
and discussion record link this note and state the remaining global bound.

