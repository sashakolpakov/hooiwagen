# Polynomial curves, succinct circuits, and the basis-input boundary

Alexander Kolpakov

6 December 2026. Independent research audit; published manuscripts unchanged.

The explicit-degree curve algorithm passes. It prices a supplied family of
syndromes and recovery of its sparse words. It does not construct that family
from an arbitrary lattice basis. Replacing explicit degree by arbitrary
circuit size introduces a different problem: sparse-univariate root existence
is already NP-complete. The physical and module examples below make the input
representation distinction precise; they do not prove hardness of the original
basis-input SVP target.

## Sources and status

The checked [POLYNOMIAL_SYNDROME_CURVE.md](POLYNOMIAL_SYNDROME_CURVE.md) has SHA-256

    52269f55f398a1c979e6f52a37ee68340ff87b1b1e9be52758aaa13e1e10e9d5

Two independent readings checked its complete-list and fixed-support arguments.
The initial [FROBENIUS_QUADRATIC_WORD_FEASIBILITY.md](FROBENIUS_QUADRATIC_WORD_FEASIBILITY.md)
checked here has SHA-256

    6f10ae47fdedd90c870557d12a9e445ff1af5d34fb90a359a4322bf2710e880d

That version contains the characteristic-three syndrome construction. The
physical-cost and unique-membership constructions below were checked from
their explicit equations during the subsequent discussion; they are not
assertions about additions to that frozen version.

## What the curve algorithm computes

For a word with \(t\le s\) occupied sites, its leading Hankel matrix is
\[
 V\operatorname{diag}(c_d\omega^{bd})V^{\mathsf T}.
\]
Its determinant is nonzero: this is an algebraic Vandermonde factorization,
not a positivity argument. An identically zero determinant safely excludes
that support size. A specialization where it vanishes cannot be a word of
that size; its actual size is tested separately.

The Cramer locator has parameter degree at most \(th\). If it has fewer than
\(t\) identity site roots, every compatible parameter is among at most \(Nth\)
roots of nonzero site polynomials. If it has \(t\) identity roots, they fix the
support. Constant Vandermonde inversion gives coefficient polynomials of
degree at most \(h\). An excess-moment equation or a nonconstant coefficient's
finite alphabet then gives polynomially many candidate parameters. Otherwise
one constant word works throughout the field. The zero word is tested
separately.

Summing over support sizes gives polynomially many root extractions and exact
verifications. The cost charges numerical \(N,s,h,|C|\), extension degree and
field bit length. It does not scan \(p\) parameters when \(p\) has binary size
and \(h\ll p\). Finite-field factoring gives expected polynomial time, with
exact verification. Uniqueness of a word at a fixed parameter follows from
Vandermonde independence on the union of two supports, of size at most \(2s\).

Two output conventions need clarification:

* A constant polynomial function may be written nonconstantly, for example
  \(A^p-A+c\). Reduce modulo \(A^p-A\), or merge an enumerated full parameter
  set. In the latter case \(h\ge p\), so this respects the degree cost.
* Distinct allowed integer coefficients must have distinct residues, or the
  **entire integer-lift output** must be charged or represented compactly.
  Small per-coordinate lift menus can have an exponential Cartesian product.

The Hankel, locator and Vandermonde mechanism is classical sparse
interpolation/BCH decoding; see Ben-Or and Tiwari,
[STOC 1988](https://doi.org/10.1145/62212.62241), and the earlier
[INERT_MOMENT_RECOVERY.md](INERT_MOMENT_RECOVERY.md).
The additional argument processes an explicit parameter family, including
exceptional parameters. This audit does not establish its external novelty.

## The table-transfer consequence

At the largest actual support size \(t\), the locator vanishes at \(t\) sites.
At a smaller-support label all relevant maximal Hankel minors vanish, so it
vanishes at every site. There are at least \(tp\) parameter/site incidences.
Without an identity site root, the degree bound permits at most \(Nth\).
Thus \(p>Nh\) forces a fixed site.

Replacing readings by \(P_{j+1}-\eta P_j\) removes that site whenever present.
Maximum support decreases across the entire table, including smaller-support
labels; degrees do not increase and enough readings remain. Iteration puts
the table on one support of size at most \(s\). The alphabet inequality then
forces constant coefficients. The signed-monomial counterexample checks;
\(N\ge8\) also makes it satisfy the second inequality while failing the first.

This complements the [native-size and progression audits](MOMENT_TRANSFER_AUDIT.md).
It uses consecutive checks, sparsity and explicit degree. It is not a theorem
about arbitrary defining sets or arbitrary physical metrics.

## Arbitrary succinct curves

Milovanov's deterministic parsimonious reduction proves NP-completeness of
sparse-univariate root existence in fixed characteristic. It uses Frobenius
coordinate extraction and independent field coefficients to combine equations.
See [the primary paper, Theorem 1 and Corollary 1](https://www.lirmm.fr/~ashen/racaf/2019-milovanov-ipl.pdf).
The generic circuit/root obstruction is therefore prior work.

The frozen characteristic-three specialization checks. The factors
\(X^f\pm X^{f/2}-1\) of \(X^N+1\), \(N=2f\), are irreducible because their
roots have order \(2N\) and \(3\) has order \(f\) modulo \(2N\).
Trace-dual coordinates turn a Boolean circuit into quadratic coordinate
equations. Packing in the index-two subfield and selecting a line avoiding
the unwanted signed-unit values leaves \(1\) as the only allowed unit reading.
Every parameter still has realizable native readings. Its physical cost is
uncharged, and the image is generally nonadditive.

Compared with the positive theorem, both the algebraic degree and the
parameter domain change: here the parameter runs over a growing extension,
not just the prime field. This does not settle the special parameter families
that a written lattice basis might generate.

## Physical cost and scalar closure

Take \(p\equiv3\pmod8\), \(p>N\), and \(f=N/2\). A prime above \(p\) in
\(\mathbb Q(\sqrt{-2})\) has generator \(\gamma\) with
\(\gamma\bar\gamma=p\). Its extension \(P=\gamma R_N\) satisfies
\[
 N(P)=p^f,\qquad \min_{0\ne x\in P}q_0(x)=p.
\]
The downstairs norm is \(p\); the upstairs absolute ideal norm is \(p^f\).
If \(r^2=-2\bmod p\), the irreducible factor
\(X^f-rX^{f/2}-1\) supplies the required residue-field power basis.
Fixed-progression prime supply and polynomial searches find \(p,r\) in
polynomial time in numerical \(N\).

Use power-basis coordinates of \(A=x\bmod P\): one coordinate \(t\), \(w\)
wire coordinates, and padding. The homogeneous equations
\[
 x_i(x_i-t)=0,\quad zt-xy=0,\quad t(z+x-t)=0,\quad
 t(z_{\rm out}-t)=0
\]
encode Booleanity, AND, NOT and acceptance. At \(t=0\), Booleanity kills every
wire; otherwise division by \(t\) recovers the circuit. Pair padding variables
using \(u^2+v^2=0\), and use \(u^2=0\) for a final unpaired coordinate.
They are \(\mathbb F_p\)-coordinates, where \(-1\) is nonsquare, not arbitrary
elements of the even-degree extension. With \(G\) gate equations,
\(f\ge w+2G+2\) suffices for at most \(f\) total equations. Independent basis
coefficients pack them into one homogeneous Frobenius-quadratic equation.

On YES, \(t=1\) gives a binary coefficient word of squared norm at most \(f<p\).
On NO, only residue zero is feasible: the nonzero physical set is precisely
\(P\setminus\{0\}\), with minimum \(p\). This charges physical word energy.
The feasible set is still generally nonlinear. A union of rotations retains
the gap but need not be one quadratic equation or an additive set.

Its scalar closure pinpoints the representation cost. It always contains
\(P\). On YES it also contains an element outside \(P\), so its \(R_N\)-span
is \(R_N\), since \(P\) is maximal. On NO its span is \(P\).
Producing a basis of that span would already decide the encoded problem.
Scalar closure therefore does not supply a lattice reduction for free.

## A promised module given by a membership circuit

Suppose a circuit has a unique satisfying binary word \(a\in R_N/P\).
The residue predicate
\[
 y=0:\ x=0;\qquad
 y\ne0:\ x/y\text{ is an accepting binary word}
\]
is exactly the inverse image of the line \(x=ay\). This is a free rank-two
module: its determinant ideal \(P\) is principal. Its index is \(p^f\).
For \(p>f+1\), the word \((a,1)\) costs at most \(f+1<p\).
Every nonzero word of cost below \(p\) has \(y\ne0\bmod P\), and reveals
\(a=x/y\).

Unique-solution isolation and verification turn a solver for this
membership-circuit promise into a randomized SAT solver; see
[Valiant--Vazirani](https://ics.uci.edu/~vazirani/ValVaz.pdf).
Unpromised calls must be time-capped and outputs verified. On UNSAT the
predicate gives \(P\oplus P\), with index \(p^{2f}\), so it does not satisfy
the unique-line index promise.

A written basis, however, gives \(a\) immediately. Reduce its columns modulo
\(P\): some column has nonzero second coordinate because they span the residue
line, and division reveals the slope. The reduction has not produced that
basis. An opaque equality oracle additionally gives the unstructured-search
query obstruction; it is not a gate lower bound for a written circuit or basis.

These are consequences in specified input models, not unconditional
impossibility results for quantum quasipolynomial algorithms or original SVP.

## A fixed-prime separation on the same lattices

The subsequently pinned
[MEMBERSHIP_VERSUS_MARKED_GRAM.md](../dyadic-single-row/MEMBERSHIP_VERSUS_MARKED_GRAM.md)
has SHA-256

    04b03d94d5aa0b5317b07ce7ec9a3586eff6bb42c7816d25bd60782976fe4046

The minimum formula, valuation-sensitive membership circuit, isolation
reduction, black-box query bound and marked-Gram algorithm passed an
independent read-only audit at this hash. No new numerical test of the quantum
subroutines was performed. It strengthens the representation comparison using
the fixed prime three.
Put \(\gamma=1+\sqrt{-2}\), \(M=\lceil2\sqrt{f+1}\rceil\), and choose the least
\(k\) with \(3^k>64M^2\). For a binary power-basis word \(a\) and
\(t\in\{0,1,X,\ldots,X^{f-1}\}\), let
\[
 L_{a-t}=\{(x,Mz):x-(a-t)z\in\gamma^k R_N\}.
\]
Its exact first shell is the signed scalar orbit of \((a-t,M)\).
For \(z=0\) the energy is at least \(3^k\), while \(q_0(z)\ge2\) costs
at least \(2M^2\). For a signed monomial \(z\), other lifts are separated
by length \(3^{k/2}>2\sqrt f\). Thus
\[
 \mu(L_{a-t})=M^2+q_0(a-t).
\]
The \(f+1\) values recover the bits of \(a\) by squared-distance differences.
The known index is independent of the slope.

The membership construction handles nonunit \(z\) correctly: divide both
coordinates by their common forced power \(\gamma^v\), read the slope modulo
\(\gamma\), test the candidate witness, and verify the full congruence modulo
\(\gamma^k\). Ignoring this valuation branch would not implement the module.
The common integer period \(M3^k\) bounds the circuit input length.

The same family is already solvable from an abstract marked Gram matrix by
the repository's existing algorithms. Set \(B=M^2+f\). The whole lattice's
squared normalized determinant is \(M3^{k/2}>8M^2>B\). The canonical
filtration prefix through normalized covolume \(\sqrt B\) is proper, nonzero,
and contains every vector through \(B\). Invariance under the irreducible
scalar mark forces its dimension to be \(N\), so it is the whole minimum-bearing
field line. Its saturated intersection is \(R_N(a-t,M)\).

On that unary lattice the metric is \(q_0((a-t)z)+M^2q_0(z)\); its squared
normalized determinant is at least \(M^2\). Hence \(B/g<5/4\), within the
old rank-one closed-ball theorem with \(c=3/2\). Filtration plus that theorem
gives bounded-error quantum quasipolynomial exact search, with polynomial
dependence on the written bit length. This uses
[REAL_SLOPE_FILTRATION.md](../../REAL_SLOPE_FILTRATION.md#extracting-the-line)
and [TRACE_BOUND_EXACT_SVP.md](../../TRACE_BOUND_EXACT_SVP.md), not a new
unrestricted solver.

This is a useful distinction: black-box membership is exponentially costly
on this family, readable circuit membership encodes unique satisfiability,
and an abstract marked Gram supports the existing QP algorithm. The hard
predicate construction does not provide that Gram matrix. Its hardness cannot
be transferred to the original input representation.

The subsequent [one-value variant](../dyadic-single-row/ONE_VALUE_MEMBERSHIP.md)
uses a public scalar-compatible shear with binary-place weights. This packs
the isolated assignment into one exact minimum of polynomial bit length,
while increasing its numerical value exponentially. Its conclusion remains
about the membership representation; the marked-Gram algorithm is retained.
The independent audit passed at SHA-256

    f206777ee9905a3f4612cb21b56262a67f78732a99e6dd40492bb04f7a294e52

In particular, the global perturbation cannot change the winning integral
grade, scalar symmetry preserves every tie, and the ceiling in the new cap
leaves the unary determinant ratio strictly below \(3/2\).

## Independent finite arithmetic

The [frozen protocol and replay](curve-audit/README.md) use \(N=8,p=11,f=4\).
All \(14,641\) field elements were checked, including \(58,564\) coordinate
identities and \(29,282\) packed-polynomial value comparisons. The satisfiable
system has exactly the eleven residues \((b,b,0,0)\); the contradictory system
has only zero. The word \(1+X\) has physical cost two. Exact multiplication by
\(\gamma=3+X^2+X^6\) has Gram \(11I_8\), proving minimum eleven for its ideal.
The [recorded results](../../../code/research-audits/lee-local-density/curve-audit/results.json) report 2.598 seconds.

This particular YES residue set is an additive \(\mathbb F_{11}\)-line, but
is not closed under multiplication by \(X\). It is not an example of a
nonadditive YES set and is not a module-SVP hardness test. No ambient lattice
ball was enumerated and no quantum computation was performed.

## Remaining operation

The original input already has linear membership and a written basis. A
successful next operation must exploit those data to acquire and price a
minimum-containing family, including words above a child's first shell.
The curve algorithm supplies a valid backend after such acquisition.
Neither an arbitrary circuit nor a hard membership oracle supplies that step.
No unrestricted solver or first-minimum hardness theorem for basis-input
dyadic lattices is established by this audit.
