# Reading physical coordinates from quadratic sections

For a fixed native target and grade split, one can recover a physical child of arbitrarily high affine rank if a small number of its quadratic entries remain undetermined by its linear coordinates. On a degree-eight first-shell query at \(p=113\), both children have full affine rank four. Three possible values of one off-diagonal entry in each child suffice to recover the unique compatible word. [Exact replay](../code/experiments/conductor_quadratic_section.py)

## Acquiring the moments

Use the integer score features \(F(y)\) of the conductor join, with first coordinate 1. At every child retain the integer span of the rows
\[
  \big(F(y),x,\operatorname{vech}(xx^{\mathsf T})\big).
\]
Here \(x\) is the vector of physical coefficients in that child and \(\operatorname{vech}\) keeps one copy of each diagonal and off-diagonal entry. A subset of the child's sites embeds by zeros. For rows with constant coordinates \(c,d\), physical vectors \(u,v\), and symmetric blocks \(Q,R\), the merged physical entries are
\[
     du+cv,\qquad dQ+cR+uv^{\mathsf T}+vu^{\mathsf T}.
\]
These formulas and the score-feature addition map are bilinear on arbitrary integer combinations. On attained rows they equal the features of the summed word. Taking all products of the two row bases, combining the permitted grade and parity splits, and reducing to row Hermite normal form therefore gives the exact integer span at each node. [Conductor feature transfer and physical projection](../code/experiments/conductor_physical_section.py)

At the requested split reflect the right score by the parent target \(T\), retain its original physical entries, and use disjoint payload coordinates for left and right. Compute the integer kernel of the difference of the left and reflected right feature rows. Project its image onto the common constant and the two physical payloads. For each child project once more to its own row lattice
\[
 S\ \subseteq\ \mathbb Z^{1+m+m(m+1)/2},
\]
where \(m\) is its physical dimension. Every genuine pair contributes \((1,x,\operatorname{vech}(xx^{\mathsf T}))\in S\) on each side. A constant-coordinate image different from \(\mathbb Z\) certifies emptiness. Candidate pairs will be tested in the original coordinates.

All these operations have polynomial bit cost in the feature dimension, \(n\), the explicit grade cap and the feature-entry bit bound. In a marginal module the attained generating rows have polynomial bit length even when there are many words. To bound its HNF, project to a full set of pivot coordinates. The index in that projection is at most the absolute value of a full-rank minor of bounded attained rows. Each nonpivot coordinate is a rational linear function on the pivot coordinates with coefficients bounded by ratios of minors from the same rows. The determinant bound gives polynomial bit length for the whole marginal HNF. The final fiber product and projections use standard integer-kernel and HNF algorithms a fixed number of times per split.

## Pricing one child

Use the rational row span of \(S\) and let \(r\) be the rank of its columns for \((1,x)\). Write \(d=\operatorname{rank}(S)-r\). In coordinate order constant, linear, quadratic, the pivot columns of row HNF give \(r\) independent affine coordinates and \(d\) quadratic entries. If the constant has image \(\mathbb Z\), the first pivot is the constant. Write \(s=(1,x_{j_2},\ldots,x_{j_r})^{\mathsf T}\) on a genuine point.

At exact grade \(e\), enumerate the \(d\) quadratic pivots. A diagonal pivot is a square from zero to \(e\), and an off-diagonal pivot belongs to \([-\lfloor e/2\rfloor,\lfloor e/2\rfloor]\) by \(2|x_i x_j|\le x_i^2+x_j^2\). Call the resulting assignment count \(A\), bounded by \((2e+1)^d\). A resource cap on \(d\) or \(A\) may report an unresolved query.

For a fixed assignment every column is a rational linear function of \(s\). Indeed, express the column as a combination of all pivot columns and substitute the assigned quadratic values, using the first entry of \(s\) for the constant term. For each physical index \(i\) apply this construction to the \(r\) columns
\[
       x_i,\quad x_i x_{j_2},\ldots,x_i x_{j_r}.
\]
The resulting rational \(r\)-square matrix \(M_i\) satisfies \(M_i s=x_i s\) on every physical solution.

Compute the integer roots of the characteristic polynomial of \(M_i\) within \([-\sqrt e,\sqrt e]\). For each candidate value intersect its eigenspace with the linear system for the previously chosen coordinates. Keep the prefix only if this intersection has a vector with first coordinate 1. This last test compares the rank of the stacked system to the rank after its first column is deleted. At each depth the nonzero simultaneous eigenspaces belonging to distinct prefixes are in direct sum. For the first coordinate this is the independence of distinct eigenspaces of one matrix. Within each prefix space, subspaces for distinct next eigenvalues are again independent as subspaces of the corresponding ambient eigenspaces. Induction bounds the number of live prefixes by \(r\), without an assumption that the matrices commute on the ambient space.

At full depth the prefix gives all \(m\) physical coordinates. Check the grade, the assigned pivots, and membership of the actual quadratic row in the integer HNF. Every genuine word survives. Recompute ranks from the stacked original rational equations to keep coefficient sizes polynomial. Each assignment costs polynomial bit time by exact univariate factorization and rational linear algebra, and yields at most \(r\) words. Thus the left and right lists together cost \((A_L+A_R)\operatorname{poly}(S_{\rm in},B)\) for a fixed polynomial-size dictionary of polynomial-bit values. Here \(S_{\rm in}\) is the written input length and \(B\) the explicit grade cap.

Sort the two lists on their actual complementary integer scores. A common key and verified local grades, parities and input membership give a genuine parent word. For a witness, store one representative at each occupied key. For exact counts in the full native domain, multiply the two distinct-word multiplicities at each common key. Writing every vector adds the output size. This join pays for the two list lengths additively. It requires no prior key guess. With centered native coefficients there are \(O(B)\) possible root carries and \(O(B)\) grade splits at one grade. Summing these costs over grades sets the full threshold budget. A shortest vector is certified when a verified word is found and every smaller grade has been excluded. An unresolved smaller-grade branch remains a certification obligation. There is no uniform bound on \(d\) for arbitrary inputs.

If only one list fits its cap, each of its attained scores gives an exact new query for the other child. Fix the known feature to the single row \(F(y)\) at that score and form the same HNF fiber product with the other marginal. The known side's payload can be zero in this auxiliary calculation because only the other side's projection will be used. Any compatible opposite word belongs to the refined section. Rerun the quadratic readout on it and verify the resulting pairs. Group equal scores to make one call per distinct known score. If the known side uses \(A\) assignments and rank \(r\), and all refined opposite sections cost at most \(A'\) assignments, the work is \(O((1+rA)(1+A')\operatorname{poly}(S_{\rm in},B))\) plus any requested output. A refined call exceeding its cap stays unresolved. A certified empty side suffices to exclude a branch.

## Two native first-shell queries

The replay checks every compiled marginal HNF against exhaustive generation at each grade and parity through five. Independently it compares the recovered pairs to the full original first shell.

| Native input | Split, raw target, left parity | Features | Joint physical affine rank | Child affine ranks | Quadratic defects | Assignments per child | Child list sizes |
|---|---|---|---:|---|---|---|---|
| \(n=8,p=113,\omega=35\) | \((3,2),-113,\mathrm{even}\) | degree 1, periods 5 and 7 | 5 | 4, 4 | 1, 1 | 3, 3 | 3, 1 |
| \(n=8,p=241,\omega=111\) | \((3,2),-241,\mathrm{even}\) | degree 0, periods 5, 7 and 11 | 3 | 3, 3 | 0, 0 | 1, 1 | 1, 1 |

The first query returns \((-1,-1,0,-1,-1,0,-1,0)\). The second returns \((0,-1,-1,1,1,0,1,0)\). Both words have squared norm five. The first uses the allowed off-diagonal integers \(-1,0,1\) on each side. The second requires no quadratic values to be guessed. The grade and target in this table specify the individual replay queries. [Implementation and independent shell checks](../code/experiments/conductor_quadratic_section.py)

A further run on \(p=113\) tests **every** carry, grade split and common raw parity through energy five with quadratic defect capped at two and at most 25 assignments per child query. The one-sided continuation excludes the last outstanding grade-four branch. In that branch the left grade-one words give scores \(15\) and \(-15\). Both refined right grade-three sections have defect two, and nine assignments each certify emptiness. All lower grades are then excluded. At grade five the method returns 26 of the 32 independently verified shortest words. One grade-five branch remains unresolved, which affects shell counting but leaves the certified minimum at five.
