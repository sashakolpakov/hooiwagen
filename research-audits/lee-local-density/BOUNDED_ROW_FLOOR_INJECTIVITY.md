# A bounded coefficient-sum check cannot supply a dense dyadic floor

The zeroth Reed–Solomon syndrome has a useful ordinary-lattice property. If an integer word satisfies \(\sum_i x_i\equiv h\pmod q\), with \(q>2h\), and \(\|x\|_2^2\le h\), its sum equals \(h\). The inequalities \(\sum_i x_i\le\sum_i|x_i|\le\sum_i x_i^2\) then force a binary word of weight \(h\). A signed coefficient sum similarly forces signed-binary words. This can certify a common affine floor.

Closing such a check under a dyadic ring action removes its low-weight multiplicity. The obstruction applies to every bounded integer row, not only the all-ones row. It is an injectivity result, not an efficient syndrome inversion algorithm.

## Injectivity theorem

Let \(R=\mathbb Z[X]/(X^n+1)\), with \(n\) dyadic, and let \(J\) be its signed coefficient rotation. Let \(I\subseteq R\) be an ideal. Suppose a nonzero integer row \(a\) satisfies
\[
 \langle a,z\rangle\equiv0\pmod q\quad(z\in I),
 \qquad \|a\|_\infty\le C .
\]
For \(h\ge1\) and \(q>2Ch\), every coset of \(I\) contains at most one word of coefficient Lee weight at most \(h\). The modulus need not be prime or split.

If \(x,x'\) are two such words, put \(z=x-x'\in I\). For every \(0\le j<n\),
\[
 J^jz\in I,\qquad
 |\langle a,J^jz\rangle|\le C\|z\|_1\le2Ch<q .
\]
The congruences imply exact equalities \(\langle a,J^jz\rangle=0\). The rotations of a nonzero row span the entire rational dual space: the minimal polynomial \(X^n+1\) is irreducible over \(\mathbb Q\). Hence \(z=0\).

For any signed coefficient-sum row \(C=1\), the condition \(q>2h\) which certified the ordinary signed-binary floor therefore also makes the low-weight fiber a singleton after ring closure. Changing the sign pattern cannot rescue that direct transplant. Different nonlinear or metric floor constructions are not excluded.

## Several tracks

For \(R^r\), let integer rows \(a_1,\ldots,a_s\), with coefficients bounded by \(C\), annihilate a submodule \(I\) modulo \(q\). The same proof shows that the difference of two same-coset words of total Lee weight at most \(h\) lies in
\[
 V=\bigcap_{i,j}\ker(a_iJ^j),\qquad 0\le j<n .
\]
This is a computable rational \(K\)-linear subspace. Full dual span implies injectivity; otherwise the statement only identifies a linear restriction. It does not price optimization or integer lifting in that subspace.

## Scope and exact check

The argument uses coefficient Lee weight. An arbitrary invariant-metric ball need not have this bound. Unrestricted finite-field evaluation rows can have large centered coefficients and need not satisfy \(q>2Ch\).

The frozen check uses degree eight, all 256 signed rows, modulus seven, and all 833 integer words of Lee weight at most three. It tests the full eight-reading syndrome. At the strict boundary \(q=2h=6\), the all-ones row gives the same full syndrome to \(3\) and \(-3X\). This tests sharpness for general Lee words, not binary words. [Protocol and replay](bounded-row-floor/PROTOCOL.md)

Related: [binary-affine floor bounds](EXACT_AFFINE_FLOOR_LIMITS.md), [the old dense coset's actual nearest shell](exact-floor-audit/RESULTS.md), and [prior reductions](../original-target-2026-12-05/continuation/AFFINE_HASH_PRIOR_AND_SCOPE.md). Published manuscripts are unchanged.
