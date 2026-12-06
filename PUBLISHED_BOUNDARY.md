The primary paper and its Lean sources are now available:
[Galactic quasi-polynomial quantum algorithms for integral and module lattices](https://github.com/anthropics/formal-math/tree/487d55985d80f85f6b749248c513ec43eae38336/lattices).
The local source is pinned at commit
\(487d55985d80f85f6b749248c513ec43eae38336\), with a file-hash
[manifest](research_sources/UPSTREAM_SOURCE.json).
The original worst-case exact-SVP objective in this workspace is unchanged.
The released Lean project passed its local build with the pinned Lean
4.34.1 toolchain: 8175 jobs, including `Solution.Paper1` and
`Solution.Machine`. Its tracked source remains unchanged. The local
[audit driver](research_sources/check_published.py) then checked all
248 named paper-1 and machine theorems. Their dependencies contain only
`propext`, `Classical.choice` and `Quot.sound`, as recorded in the
[audit report](research_sources/published_audit.json) and
[axiom log](research_sources/published_axioms.log). The separate
Comparator statement comparison and independent nanoda replay were not
performed here. This local validation does not change the approximate
scope of the published SVP theorem.

**The available positive theorem.** With \(D=rn\), the printed Theorem B
and its Lean statements give

\[
\Phi_D=\frac{(\sqrt D+7)^2}{2\pi},\qquad
\|y_j\|\le\Phi_D\,\operatorname{nd}_j(L)\le\Phi_D\,\lambda_j(L).
\tag{1}
\]

The formal statement is
[Theorem_Bb](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/PaperDefs/P01/PartTwo.lean#L426).
The list decoder is
[Theorem_Ba](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/PaperDefs/P01/PartTwo.lean#L414):
for \(\gamma>1\) it guarantees a radius at least
\(\operatorname{nd}_{\min}(L)/\gamma\). These are approximation and
determinant-scale guarantees, not an assertion that a returned vector is
an exact shortest vector.

For fixed \(\gamma\) and fixed ring rank the work is quasipolynomial in
the degree and polynomial in input length. The integral-lattice results
include exact norm-one detection and orthogonal decomposition; these are
different from minimizing an arbitrary positive integral Gram form.
The scope is visible directly in
[Cases.lean](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/PaperDefs/P01/Cases.lean#L393)
and in [PartOne.lean](https://github.com/anthropics/formal-math/blob/487d55985d80f85f6b749248c513ec43eae38336/lattices/PaperDefs/P01/PartOne.lean).

**Where the scalar tower enters.** The printed Lemma 23.1 restricts the
metric by half the relative trace, preserving the Euclidean point set.
Construction 23.4 restricts a rank-two problem to rank four, then uses
Approx with a rank-two oracle at the next level. It does not recursively
double the rank at every level. Lemma 23.6 obtains

\[
t_N(\beta)\le(2N\beta)^c
   \bigl(1+t_{N/2}((2N)^c)\bigr)
   \le 2^{O(\log^2 N)}\beta^{O(1)}.
\tag{2}
\]

The recursive input-length bound is independent of \(\beta\). The
objects produced are integral forms and canonical-filtration terms.
This supplies a positive realization of scalar-tower reasoning for that
task; (2) is not an exact-SVP recurrence.

**A quantitative separation from our primitive decoder.** The following
calculation is our own, using the rank-one ideal description already
proved in [CORRELATION_ROUTE.md](CORRELATION_ROUTE.md).
Let \(I\subset K=\mathbb Q(\zeta_{2n})\), let

\[
q(x)=\frac{\operatorname{Tr}(\alpha x\bar x)}n,\qquad
P=\alpha I\bar I,\qquad \Delta=\det G=N(P),
\]

and let \(v\in I\setminus\pi I\). Put \(A=(v)I^{-1}\).
Arithmetic-geometric mean gives

\[
q(v)^n\ge N(\alpha v\bar v)=\Delta\,N(A)^2.
\tag{3}
\]

If \(v\) does not generate \(I\), then \(A\ne R\). Primitivity excludes
the unique prime above two. Every remaining prime ideal has norm at least
\(2n+1\), because its residue field contains a primitive \(2n\)-th root.
Consequently

\[
N(A)\ge2n+1,\qquad q(v)^n\ge\Delta(2n+1)^2>4\Delta.
\tag{4}
\]

On the other hand \(M=\pi I\) has Gram determinant \(4\Delta\), so

\[
\operatorname{nd}_{\min}(M)
 \le\operatorname{nd}(M)=(4\Delta)^{1/(2n)}
 <\sqrt{q(v)}.
\tag{5}
\]

For a representative \(\delta\) of the primitive residue, solving our
coset problem is closest-point search for \(M\) at the target
\(-\delta\). The radius lower bound supplied by the published theorem is
below the distance of **any primitive nongenerator**. In a nonfree
rank-one module every point is a nongenerator, so (4)--(5) apply to
every point of the target coset, for every invariant integral metric.
This comparison concerns what the theorem guarantees, not what an
implementation might return beyond that guarantee.

Both existing exact test cases exhibit the separation:

\[
\begin{array}{c|c|c|c}
 &n& q(v)^n & \det(\pi L)\\ \hline
\text{nonfree order-seventeen class}&32&3^{32}&4\\
\text{free norm-97 nongenerator}&16&10^{16}
   &4\cdot238597079296 .
\end{array}
\]

Here determinants mean Gram determinants. In both rows the middle
quantity strictly exceeds the last one. The integer replay
[published_boundary.py](experiments/published_boundary.py) verifies
the determinant transport, the allocation-norm identity and the
comparison without floating-point roots.

**Taking the list parameter to one does not retain the stated time bound.**
Even for the standard coefficient lattice, the primitive target has
distance one from \(M=\pi R\), whereas
\(\operatorname{nd}_{\min}(M)\le2^{1/n}\). To obtain a radius lower bound
of one from Theorem B(a), its parameter must satisfy
\[
1<\gamma\le2^{1/n}.
\]
The paper uses the least \(J\ge1\) such that
\[
v_J=\frac{(J+1)^{(J+1)/(2J)}}{\sqrt J}<\gamma,
\qquad r_*=\max\{r+1,2J-1\}.
\]
The exact identity \(v_J^{2J}=(J+1)^{J+1}/J^J>J+1\) implies
\((J+1)^n<2^{2J}\). Thus \(2J>n\), and, for \(n=2^k\) with \(k\ge2\),
\[
2^{n(k-1)}=(n/2)^n<(J+1)^n<2^{2J},
\qquad J>\frac{n(k-1)}2.
\]
Consequently \(r_*=\Omega(n\log n)\). Substituting this auxiliary rank
in the published work expression does not give a quasipolynomial bound
for fixed original ring rank. This concerns that bound, not a lower
bound on the problem. The replay also computes the exact least \(J\)
at this limiting \(\gamma\) for six degrees, by integer powers alone.

The public result therefore supplies powerful new approximation and
sampling tools, and establishes an algorithm behind the circulating
title. It does not settle the stronger primitive optimization specified
here. Closing that optimization still requires an additional theorem;
renaming (1) as exact SVP or rescaling away integrality would not provide it.
