# Signed endpoints over a continuous family of rows

Balanced interval representatives acquire the endpoints for an entire
low-dimensional family of physical objectives. The construction includes
lower-dimensional faces, where ties can occur only at isolated directions.
It uses no table indexed by the numerical prime. Its conclusion concerns
endpoint words and their priorities, not the whole residue histogram.

## Input and bound

Let an explicit layered DAG emit integer words \(x\in\mathbb Z^n\), one
coordinate per layer. Its states include the required energy and score
counters. Write \(S\ge n+1\) for its size, including transitions.
For example, the coefficient ball \(q(x)\le B\) at fixed integral score
\(w\cdot x=s\), \(\|w\|_\infty\le W\), has polynomial size in
\(n,B,W\): a prefix score has magnitude at most \(BW\).
No native syndrome is included in these states.

Fix a prime \(p\), the native linear evaluation
\(e(x)=\sum_i\omega^i x_i\in\mathbb F_p\), and physical-coordinate
polynomial marks \(M\) of degree at most \(k\). Eligibility means
\(M(x)e(x)\ne0\). Given integer rows \(h_1,\ldots,h_d\), put
\[
 H(x)=(h_1\cdot x,\ldots,h_d\cdot x),\qquad
 R=\binom{n+k+1}{k+1}.
\]
The parameter \(c\in\mathbb R^d\) orders words by decreasing \(c\cdot H(x)\),
with a fixed lexicographic order breaking ties. Redundant rows can first
be removed by rational linear algebra, so assume \(d\le n\).

There is a deterministic construction of a finite partition into relatively
open rational polyhedral cones, including all faces. For each cone it
stores at most \(2R\) complete words. For **every** parameter in that cone
and **every** degree-\(k\) mark, its first two distinct eligible words are
obtained by filtering and ordering this list. Empty and singleton answers
are included. If \(\beta\) bounds written integer heights, the bit cost is
\[
       (S(R+1))^{O((d+1)\log(2n))}
                    \operatorname{poly}(\beta,\log p).       \tag{1}
\]
For polylogarithmic \(d,k\) and quasipolynomial explicit DAG size, this is
quasipolynomial in the full input length. Numerical lift magnitudes enter
through their bit lengths.

## Two representative layers on an interval

For each balanced interval of coordinate positions and each pair of DAG
boundary states, store actual segment words with their monomial evaluation
vectors through degree \(k+1\) over \(\mathbb F_p\). Their dimension is at
most \(R\). Sort candidates by the parameter objective and lexicographic
tie-breaking. Greedily retain an independent set of their vectors; then
greedily retain an independent set from the remaining candidates. Keep
the **original** vectors and word witnesses, rather than the reduced rows.
Merge duplicate physical words within the same interval/state-pair.

A discarded vector is spanned in each of the two disjoint layers by earlier
retained vectors. Any linear functional nonzero on it is therefore nonzero
on two distinct earlier retained words. For a fixed outside completion,
\[
              x_{\rm interval}\longmapsto M(x)e(x)
\]
is such a functional on these monomials. Substitutions preserve DAG
compatibility, energy and score. Appending the same outside word also
preserves objective priority and lexicographic comparisons. Thus neither
of the first two eligible words can require a discarded segment.
The argument works for every polynomial functional of degree at most
\(k+1\), which is the induction invariant at internal intervals.
[Endpoint representative lemma](SIGNED_ENDPOINT_EXCHANGE.md)

At a parent interval, concatenate every pair of retained child records
with compatible middle states, then take two representative layers again.
There are polynomially many candidates in \(S,R\) at each interval/state-pair.
Apply the same compression to the union of accepting root records, including
all permitted final energies. This last step makes the complete stored list
have size at most \(2R\). The invariant proves the claimed query property.

## Parallel arrangement rounds

The choices above depend on \(c\), but only through comparisons
\[
                    c\cdot(H(a)-H(b))\gtreqless0.            \tag{2}
\]
Start with the whole parameter space. Suppose all child lists are fixed
on one current relatively open cell. Across **all intervals at the next
balanced-tree level**, collect the comparisons between their candidate
concatenations. There are \(P=(S(R+1))^{O(1)}\) such linear forms.
Refine this cell once by their common hyperplane arrangement, retaining
all relatively open faces. On every resulting cell all candidate
priorities, including equality cases, are fixed; all greedy choices are
therefore fixed. The final accepting-record compression uses one more round.

An arrangement of \(P\) rational hyperplanes in dimension at most \(d\),
restricted to a convex cell, has \((P+1)^{O(d)}\) faces and can be enumerated
within that bound using rational linear feasibility. One direct method
enumerates the subspaces defined by at most \(d\) independent zero
comparisons, then enumerates the full-dimensional sign regions restricted
to each subspace. Incremental splitting and linear feasibility discover
only polynomially many regions to the power \(O(d)\). Old strict
inequalities are retained. Zero comparisons use lexicographic priority;
they are never replaced by a generic perturbation.

If \(N_j\) is the number of current cells, this gives
\[
              N_{j+1}\le N_j(P+1)^{O(d)}.
\]
There are \(O(\log(2n))\) rounds, proving (1). This is a **per-existing-cell**
refinement, parallel over intervals at one level. Taking a union of all
comparison hyperplanes from all existing cells before refining again
would give a different recurrence and is unnecessary.

All comparisons concern actual bounded words. If a digit has at most
\(\beta\) bits, the coefficients in (2) have \(O(\beta+\log n)\) bits
after including the input row heights. Their sizes do not grow recursively
with the number of cells or rounds. Exact linear algebra, field elimination
and rational LP consequently have polynomial written bit cost per retained
combinatorial object. A strict homogeneous system can be normalized to
slacks at least one; basic rational feasible points have determinant
bit bounds polynomial in \(d\) and the coefficient heights.
[Rational feasibility and precision accounting](CONDUCTOR_METRIC_SELECTION.md)

This constructs a partition covering all real parameters. It does not
assume an oracle that reads arbitrary real numbers. A cell stores its
sign conditions, the fixed witnesses and their symbolic linear objective
values. In particular isolated rays and other lower-dimensional
directions are included.

## Mark queries and native-aligned integer objectives

Within a cell, evaluate a supplied \(M\) on the stored words, discard the
zeros of \(M e\), and take the first two. This is polynomial in \(R\),
the monomial expansion of the mark and \(\log p\); no new arrangement
is required when marks are chosen adaptively.

One can also detect whether **some** degree-\(k\) mark has a tied foreign
maximum. At each key level, constrain its coefficient vector to vanish
on every higher retained foreign word. For each pair of different words
at that level, test whether their two evaluation functionals are both
nonzero on this coefficient space. If so, a vector avoiding both kernels
exists and is found by field linear algebra. The union of two proper
linear subspaces does not cover a vector space, including over
\(\mathbb F_2\). Query this mark to obtain a genuine tied maximum.
If no pair passes, no such mark exists: any higher eligible actual word
would force a higher retained eligible word by the representative property.
The number of tests is polynomial in \(R\).

For the native exchange theorem, an objective must be integral and
reduce to \(\kappa e\) modulo \(p\), with \(\kappa\ne0\).
Not every face admits one. This admissibility can be decided exactly
without losing any admissible direction.

Write \(T\) for the integer matrix with columns \(h_i\), after choosing
independent columns. For a cell \(C\), let \(L_C=\operatorname{span}_{\mathbb R}C\)
and \(W_C=T L_C\). Compute the lattice
\[
 \Lambda_C=(W_C\cap\mathbb Z^n)\cap
       \{a:a_i\equiv\omega^i a_0\pmod p\text{ for every }i\}.
\]
Rational kernels and integer normal forms compute its basis with
polynomial written height. Test whether \(a\mapsto a_0\bmod p\) is
nonzero on this basis. If it is zero, the cell contains no admissible
integer objective, although its endpoint list remains valid.

Otherwise choose \(z\in\Lambda_C\) with \(z_0\ne0\bmod p\), and solve
\(Tv=z\) over the rationals. Choose a rational relative-interior point
\(q\in C\). A positive multiple \(u=pDq\), with denominators cleared,
satisfies \(Tu\in p\mathbb Z^n\). For a sufficiently large integer \(N\),
\[
                         c_*=Nu+v\in C .
\]
Every strict defining form is positive on \(u\), so \(N\) is obtained
by exact rational slack comparisons. Then \(Tc_*\) is integral and has
nonzero native multiplier \(z_0\). For a cell with no strict inequalities,
use \(v\) directly. All quantities have polynomial bit height. The
objective has exactly the cell's endpoint and tie pattern.

The admissibility test is essential even when every supplied row is
native-aligned. For example, rows \(h\) and \(h+pe_0\) both reduce to
the native row, but the parameter line \(c_1+c_2=0\) gives only multiples
of \(e_0\); for \(n\ge2\) no nonzero such row is a \(p\)-unit multiple
of the native evaluation. Such a face must not be assigned a fictitious
native-aligned representative.

At a positive score and the true cap \(B=\mu(P)\), any acquired tied
foreign maximum can be passed to the checked exchange construction.
For the prime-field marks here, the strengthened exchange argument
actually excludes such ties at a sufficiently large first shell.
Logarithmic random score weights give a positive isolated winning slice
with constant probability. Original native records exposed directly
and combinations of separately computed component endpoints can still
give a minimum.
[Signed endpoint exchange](SIGNED_ENDPOINT_EXCHANGE.md) ·
[Low-weight isolation](LOW_WEIGHT_SHELL_ISOLATION.md)

## Testing identities without listing native carries

There is a useful additional simplification in characteristic \(p\).
For a chosen integral native-aligned objective \(a_g\equiv\kappa_g e\),
let
\[
 F_{g,b}(X)=\sum_{x\in X}(b\cdot\phi(x))X^{a_g\cdot x-pj_g}.
\]
The center does not affect endpoint words. For positive integer scales
\(u_g\) prime to \(p\), put \(H(X)=\sum_gF_{g,b_g}(X^{u_g})\).
The foreign part of \(H\) vanishes exactly when
\[
 XH'(X)=
 \sum_g u_g\kappa_g\sum_{x\in X}
       e(x)(b_g\cdot\phi(x))X^{u_g(a_g\cdot x-pj_g)}
                         =0.                              \tag{3}
\]
Indeed the kernel of the Euler derivative on
\(\mathbb F_p[X,X^{-1}]\) is precisely
\(\mathbb F_p[X^p,X^{-p}]\), and scaled foreign exponents remain
nonzero modulo \(p\).

Columns in (3) use degree-\((k+1)\) physical marks. Ordinary digit
transfers evaluate them at nonzero extension-field points. After shifting,
a false identity has degree with polynomial **bit length**; a root bound
and a union bound over the finite coefficient space give polynomial-bit
randomized verification of the whole relation space. No native templates
are enumerated, even for very tall cell representatives. If
\(A=\sum_{x\in X}\phi(x)\) and \(Z=\sum_{x\in X\cap P}\phi(x)\), an accepted
identity gives
\[
                     \left(\sum_g b_g\right)\cdot Z
                        =\left(\sum_g b_g\right)\cdot A.
\]
All sums here are in \(\mathbb F_p\).
[Scale relations](RECIPROCAL_SCALE_ACQUISITION.md)

The continuum theorem covers endpoint words and ties for every mark.
It does **not** assert that one sampled objective per cell preserves an
arbitrary full-histogram identity holding at a special interior parameter.
Such an identity requires its own acquisition or parameter-fitting argument.
Nor does the theorem force a tie or a useful nonzero source on every
winning slice. Those are separate coverage questions for the original minimum.

The two-row replay checks 140 open angular sectors and 140 boundary rays
against independent enumeration. At \(n=4,p=17,\omega=2\), all four
coordinate-axis directions miss a minimum, while the mixed direction
\((1,-2)\) returns one of squared norm five. It also checks an exact
nonzero-score control with ties. [Exact common-cell replay](../code/experiments/continuous_signed_windows.py)
