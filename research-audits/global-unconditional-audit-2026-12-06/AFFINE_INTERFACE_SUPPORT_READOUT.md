# Exact support readout through affine interfaces

This note replaces shared physical-variable sets by shared spaces of
binary linear readings in a Boolean support solver. It computes an exact
\(\mathbb F_2\)-affine hull together with a basis of **actual satisfying
assignments**. It does not count assignments. Its parameter is the largest
dimension of a retained affine context in a specified NNF DAG. No uniform
small bound is asserted for cyclotomic energy verifiers.

The elementary ingredients are established knowledge-compilation and
linear-algebra operations. The addition here is their explicit DAG context
bound, direct witness-hull propagation, and composition with marked height
compression, keeping original input height out of a parameter-dependent
exponent. This is analytic work only; no mathematical program, fixture, or
experiment was executed.

## 1. Input and the geometric parameter

Let \(Y\in\mathbb F_2^N\). The input is a finite, fan-in-two NNF DAG:
internal gates are AND or OR, and leaves are constants or affine systems
\(A Y=b\) over \(\mathbb F_2\). A single affine literal is the special
case of one row. Negation of a literal changes its right-hand side. Pure
conjunctions of affine systems should first be collapsed to one system
leaf, checking inconsistency by Gaussian elimination. An ordinary linear
system does not need a conditioning budget.

Let \(s\) bound the written DAG and leaf-row data. External query bits,
such as an integer threshold, may determine constant leaves or affine
right-hand sides. They are fixed during a query; the physical row vectors
and DAG are fixed. Computing these external constants has charged written
cost. The algorithm does not branch over external assignments.

For each gate \(g\), acquire the row space \(W_g\le\mathbb F_2^N\)
spanned by all affine-leaf coefficient rows below it. Use syntactic spans,
without testing semantic dependence or cancellation. The function \(f_g\)
is constant on cosets of \(\ker W_g\).

A state is \((g,U,c)\), where \(U\) is a row space in canonical reduced
basis and \(c:U\to\mathbb F_2\) is a linear functional. It asks for the
solutions of \(f_g\) on

\[
                  H(U,c)=\{y:u y=c(u)\text{ for all }u\in U\}.
                                                               \tag{1}
\]

Retain the **entire** context on descent, including rows outside \(W_g\).
Discarding such rows would invalidate the monotonicity used below.
At OR, both children inherit \(U\). At AND with children \(g_1,g_2\), put

\[
                 U'=(W_{g_1}+U)\cap(W_{g_2}+U).                \tag{2}
\]

Then \(U\subseteq U'\). Enumerate all extensions \(c'\) of \(c\) to
\(U'\), giving both children that same extended context. There are
\(2^{\dim U'-\dim U}\) extensions. Basis changes transform the
right-hand sides by the same row operations.

Start at \((g_{\rm root},0,0)\). Define \(\kappa\) as the largest
\(\dim U\) among geometrically reachable states: follow both OR children
and update (2) at AND, independently of feasibility of particular labels.
The geometry is independent of the queried threshold. With a prescribed
budget \(k\), stop if an update first exceeds it and return OVERFLOW with
its gate path and row spaces. This witnesses a budget violation for this
representation, not emptiness of the Boolean support or lattice cap.

## 2. Why conditioned children glue

Fix one extension \(c'\) at an AND gate. Then

\[
                 (W_{g_1}+U')\cap(W_{g_2}+U')=U'.             \tag{3}
\]

Both left-hand spaces contain \(U'\), and each is contained in the
corresponding \(W_{g_i}+U\), whose intersection is \(U'\). Thus, once
\(U'\) is fixed, the two feature spaces \((W_{g_i}+U')/U'\) are
independent. Every pair of feasible child feature values has a common
lift in \(\mathbb F_2^N\).

Explicitly, if \(y_i\) satisfies child \(i\) and its context, solve

\[
 U'y=c',\qquad W_{g_1}y=W_{g_1}y_1,
                    \qquad W_{g_2}y=W_{g_2}y_2.              \tag{4}
\]

Agreement on (3) is exactly the consistency condition, so (4) is solvable.
The solution satisfies both children, since each depends only on its own
feature values. Conversely every parent solution appears in one of the
extensions \(c'\). Common-word compatibility is acquired by linear
algebra here, not assumed or supplied by an oracle.

## 3. Exact affine hulls with actual witnesses

Return EMPTY for an empty state. Otherwise return at most \(N+1\) actual
satisfying assignments whose affine hull over \(\mathbb F_2\) equals that
of the state's entire solution set. Prune any finite point list by keeping
one base point and a basis of differences from it. All retained points
remain actual witnesses.

This hull is strictly binary. It is not a rational or real affine hull of
the bit vectors, or a field-linear hull of lattice words. For example,
\(\{000,110,101,011\}\) has binary affine dimension two but rational
affine dimension three.

At a constant or affine-system leaf, combine its equations with (1).
Gaussian elimination gives either inconsistency or a base point plus a
kernel basis. That base and its translates by the kernel basis are actual
witnesses spanning the affine solution set.

At OR, union and prune the two child lists. This gives the exact hull of
the union. Duplicate or overlapping OR branches cause no difficulty; OR
need not be deterministic or decomposable.

At AND and a fixed \(c'\), let the child lists be \(P_1,P_2\). If either
is empty, the branch is empty. Otherwise choose bases \(p_i\in P_i\):

1. Glue \((p_1,p_2)\) by (4), giving \(y_0\).
2. For each point in \(P_1\), glue its first-child features with those
   of \(p_2\). Similarly glue each point of \(P_2\) with the first-child
   features of \(p_1\).
3. Adjoin \(y_0+v\) for a basis of
   \(\ker(U'+W_{g_1}+W_{g_2})\).
4. Prune, then union and prune the results over all extensions \(c'\).

Every generated point satisfies the parent. For completeness, project onto
the two independent feature spaces in (3). The projected lists span the
affine hulls of the actual child feature sets. The hull of their Cartesian
product is the product of their hulls, spanned by varying one factor at a
time from a base pair. Step 3 supplies exactly the projection kernel.
Thus these actual points span the hull of every parent solution. No
arbitrary point of a child's affine hull is assumed to satisfy that child.

The list decides emptiness and provides a witness. Given a known assignment
\(y_*\), it also decides whether there is a satisfying point different
from \(y_*\): this holds exactly when a retained actual point differs
from it. If all returned points equal \(y_*\), their hull, and hence the
entire support, is that singleton. This avoids a separate exclusion gate
and avoids prefix queries for witness extraction.

## 4. Discovered DAG bound

Memoize states, including their whole canonical row space and label.
Every strict change \(U\subsetneq U'\) raises dimension. A path has at
most \(\kappa\) such changes. Starting from zero, its row space is
determined by the ordered sequence of AND-gate identities at which strict
changes occurred: update (2) is a deterministic function of \((g,U)\).
Nonchanging gates add no further choice. Consequently the total number
of possible row spaces is at most

\[
                         \sum_{j=0}^{\kappa}s^j.              \tag{5}
\]

There are at most \(s\) gates per space and \(2^\kappa\) labels per
space. At one state, an AND gate has at most \(2^\kappa\) extension
labels. Each branch uses polynomially many binary linear solves and at
most polynomially many actual witnesses. A safe total bound is

\[
       4^\kappa s\left(\sum_{j=0}^{\kappa}s^j\right)
                       \operatorname{poly}(N)
       \;=\;(s+2)^{O(\kappa+1)}\operatorname{poly}(N).        \tag{6}
\]

Written input and external-constant evaluation costs are also charged.
Space is bounded by the same expression. This is a deterministic bound;
there is no interpolation, random identity test, numerical approximation,
or equivalence-query oracle.

The capped geometric discovery has the same form with \(k\) in place
of \(\kappa\): before the first overflow, at most \(k\) strict-update
gate identities determine a context. Thus an unsuccessful budget search
is priced too. One may use feasibility pruning in actual queries, but the
stated uniform bound uses the more conservative label-independent
geometry. Completed queries return exact results; an observed OVERFLOW
must not be converted to NO.

## 5. A dense-affine separation and its scope

Let \(N\ge8\) be even and

\[
              z_i=\bigoplus_{j\ne i}Y_j,
       \qquad F(Y)=\bigwedge_{a=1}^{N/2}(z_{2a-1}\lor z_{2a}).
                                                               \tag{7}
\]

The reading matrix \(I+\mathbf1\mathbf1^\top\) is an involution over
\(\mathbb F_2\), since \(N\) is even. Its rows form a basis. Build the
AND tree by joining disjoint sets of the displayed pairs. At every join,
the child row spans are independent, so \(U'=0\) and \(\kappa=0\).
The solver acquires actual witnesses and the support hull in polynomial
time. There are \(3^{N/2}\) satisfying assignments.

Every pair already has physical-variable support equal to all \(N\)
bits, so the ordinary physical-support overlap at joins is \(N\).
This is a nonlinear example: the OR predicates are not affine systems
that can simply be collapsed by Gaussian elimination. It shows a genuine
distinction between physical overlap and affine interface dimension.
It remains an elementary invertible parity change of a decomposable
formula, not a new generic Boolean tractability claim or a cyclotomic
coverage theorem.

For a fixed DAG, \(\kappa\) is invariant under a simultaneous invertible
\(\mathbb F_2\) change of physical coordinates. Every leaf row, hence
every \(W_g\), is transported by the same linear isomorphism. Starting
from zero, each context \(U\) is transported by that isomorphism too,
because sums and intersections commute with it. All context dimensions,
including \(\kappa\), are unchanged. Thus merely rebasing the bits in
the same DAG cannot lower this parameter; a useful reduction must change
the gate decomposition, the affine-leaf structure, or the represented
support. An integer lattice basis change or a different digit encoding
may introduce carries and a different verifier. Those operations are
not simultaneous binary-linear coordinate changes of the fixed DAG and
are not covered by this invariance statement.

## 6. Original-lattice composition with a fixed input-bit exponent

Let the original positive rational marked lattice have ordinary dimension
\(D\), written bit length \(\beta\), and dyadic module rank \(r\).
First apply the existing deterministic
[marked height compression](../../MARKED_SVP_HEIGHT_COMPRESSION.md).
It produces an integral positive Gram \(G'\), an integral marking,
a protected positive integer cap \(B'\), and an integral injection back
to the original lattice. The new dimension \(d\le D\) is a multiple of
the same field degree; module rank does not increase. The Gram, marking,
and cap have combined \(O(D^8)\) bits. Its protected ball corresponds
exactly to the original incumbent ball, preserving all energy comparisons
and the complete shortest shell. Only the lift and this preprocessing
retain the original \(\beta\) dependence.

Apply exact rational Gram LLL, with parameter \(3/4\), to the full
compressed lattice, and use its complete integer basis. Conjugate the
marking and compose the lift with that unimodular basis change. Write
\(H\) for the new positive integral Gram and
\(B_{\rm LLL}=H_{11}\). Set

\[
                     t_0=\min(B',B_{\rm LLL}).                \tag{8}
\]

The compressed global minimum is at most both entries, so this retains
it; every searched word also stays in the protected ball. All subsequent
written data have size polynomial in \(D\).

Here is a dimension-only box requiring neither a short-dual quantum call
nor an image-membership gate. Let \(s_i\) be squared Gram--Schmidt
lengths. LLL gives \(s_i\ge2^{-(i-1)}B_{\rm LLL}\), with reduction
coefficients of absolute value at most \(1/2\). A word \(x\in\mathbb
Z^d\) through \(B_{\rm LLL}\) therefore satisfies

\[
 |x_i|\le 2^{(d-1)/2}+\tfrac12\sum_{j>i}|x_j|
       \le 2^{(d-1)/2}(3/2)^{d-i}<2^{2d}.                    \tag{9}
\]

For definiteness encode each coordinate by \(L=2d+2\) two's-complement
bits:

\[
 x_i(Y)=\sum_{a=0}^{L-2}2^aY_{i,a}-2^{L-1}Y_{i,L-1}.
                                                               \tag{10}
\]

This is a bijection from the full \(N=dL=O(D^2)\)-bit cube to an
integer box containing the whole cap. Every bit assignment is an actual
integer lattice word in this basis. There is no invalid code, range
predicate, or unresolved original-image constraint. The zero word has
the all-zero code.

Construct once an exact Boolean circuit for

\[
                         x(Y)^\top Hx(Y)\le T,               \tag{11}
\]

where \(T\) is an external binary integer threshold in \([0,t_0]\).
Ordinary written integer arithmetic gives size polynomial in \(D\)
after the compression above. Push negations to leaves using shared dual
rails, obtaining a polynomial-size AND/OR DAG; XOR gates can be expanded
by the same constant-size Boolean identities. Physical bit literals
are affine literals, so this supplies the required representation.
Input-acquired affine rewrites may replace it if their construction is
also charged. Threshold bits are external constants, not physical
variables whose assignments are enumerated.

For every supplied \(T\), run the hull algorithm. Since zero satisfies
(11), a nonzero original word through \(T\) exists exactly when some
returned actual witness is not the all-zero bit vector. Thus the verifier
needs no NONZERO gate, and readout needs no extra prefix pins. Binary
search on the integer interval \([0,t_0]\) uses polynomially many
queries, since \(\log(t_0+1)=\operatorname{poly}(D)\). At the first
positive feasible threshold, a nonzero returned witness is a compressed
minimum. The retained integral lift and original energy evaluation give
an original minimum.

If all required context computations fit the prescribed budget, the
result is deterministic and exact. An OVERFLOW leaves the search
unresolved, not certified infeasible. No quantum source is used in this
composition. With \(\kappa\) for the fixed post-compression verifier,
its total bound has the form

\[
                 \operatorname{poly}(D,\beta)
                   +(D+2)^{O(\kappa+1)}.                    \tag{12}
\]

In particular \(\kappa=\operatorname{polylog}(D)\) gives
quasipolynomial dimension cost and a fixed polynomial original-bit
exponent. Compression must come **before** the context-count estimate:
using an arbitrary \(\operatorname{poly}(D,\beta)\)-size uncompressed
DAG in (6) would instead permit \(\beta^{O(\kappa)}\).

## 7. All valid parity cuts at a completed threshold

At \(T\le t_0\), project the acquired binary affine hull onto the
least-significant bit of every coordinate in (10). This is exactly
\(x\bmod2\). Since the cap includes zero, the projected affine hull is
the linear space

\[
 S_T=\operatorname{span}_{\mathbb F_2}
          \{x\bmod2:x\in\mathbb Z^d, x^\top Hx\le T\}.   \tag{13}
\]

The stored actual witnesses supply generators for this space. Although
the surrounding coordinate box need not be marking-stable, the complete
physical cap is: every marking rotation has the same energy and lies in
the box by (9). Therefore \(S_T\) is invariant under the conjugated
marking modulo two. Its annihilator gives **all** homogeneous parity
equations valid on the whole cap.

The preimage

\[
            M_T=\{x\in\mathbb Z^d:x\bmod2\in S_T\}        \tag{14}
\]

is an acquired marking-stable submodule containing every capped word,
with index \(2^{d-\dim S_T}\). Integer normal form gives its basis and
original injection. This is a finite-index cut, not a rational-dimension
drop; it may be trivial if \(S_T=\mathbb F_2^d\). The parity-cut operation
is prior in [mod-four grade moments](../../MOD_FOUR_GRADE_MOMENTS.md).
Here its exact solution hull is obtained directly through the priced
affine-interface recursion, rather than by repeated count-and-pin calls.

## 8. Prior operations and the remaining structural question

The row-space gluing principle is not new. The repository's
[affine separator recovery](../../AFFINE_SEPARATOR_RECOVERY.md) uses
\(V_B\cap V_{\rm out}\) boundaries, compatible-feature joins, physical
witness recovery, and a separate exact support variant.
[Affine exception joins](../../AFFINE_EXCEPTION_JOIN.md) price actual
shared spaces and branch-tree acquisition.
[Abelian separator recovery](../../ABELIAN_SEPARATOR_RECOVERY.md)
extends intersection and compatible-character gluing to composite finite
abelian groups. These are direct antecedents of (3)--(4).

Likewise, [weighted feature windows](../../WEIGHTED_FEATURE_WINDOWS.md)
already retain actual representatives spanning feature evaluations at
every threshold under priced Cartesian joins; degree one gives exact
affine hulls, and its integral version acquires all additive congruences.
Neither affine-hull existence nor the use of actual representative points
is being claimed as new here.

For primary knowledge-compilation context,
[Koriche--Lagniez--Marquis--Thomas, EADT (IJCAI 2013)](https://ijcai.org/proceedings/2013/0145.pdf)
combines affine decisions with decomposable Boolean operations. Its stated
decomposability conditions use disjoint variable supports and restrictions
on ancestral affine clauses. Here (3) instead establishes independence
of quotient row spaces after retaining a full context. This is a
representation-sensitive algorithm, not a claim of generic efficient NNF
solving.

Computing the strongest affine envelope of a represented Boolean function
also has direct primary precedent:
[Henshall--Schachte--Søndergaard--Whiting (2010)](https://cjtcs.cs.uchicago.edu/articles/CATS2009/8/contents.html)
give an ROBDD-based algorithm. Standard Shannon conditioning and
decomposable-NNF operations are surveyed by
[Darwiche--Marquis (2002), §5](https://arxiv.org/pdf/1106.1819).
The repository's
[physical-variable compiler](PHYSICAL_VARIABLE_ACCEPTANCE_COMPILER.md)
prices retained physical overlap and exact counts; the present solver
uses affine interfaces and computes support hulls instead. It does not
import the former compiler's count formula or assume a supplied ROBDD,
tensor, or equivalence oracle.

The specific result is the automatically discovered full-context bound
(5)--(6) for an arbitrary written affine-literal NNF DAG, the direct exact
support hull with actual witnesses, and the deterministic FT/LLL
composition (8)--(14). It can improve a physical-overlap budget, as (7)
shows. It does not prove that every marked lattice has an input-acquired
minimum-preserving verifier with small \(\kappa\), or that a generic
energy verifier already has such a bound. Full or large parity hulls do
not themselves imply a small or large interface budget. A successful
budgeted readout is exact; a universal quasipolynomial coverage theorem
still requires a uniform acquired-representation or other progress bound.

## Review status

Full saved-text review is complete: the author/Socratic peer, root,
independent proof auditor, and independent as-of-results auditor all
passed the final mathematics and scope. This includes the context bound,
actual binary-hull witnesses, FT-first fixed-bit composition, protected
LLL cap, exact parity cuts, and prior attribution. No mathematical
execution or changes to frozen artifacts were performed.
