# Selecting shared target residues from two child spectra

Split an integer word into children with prescribed energies. For the native prime lattice their evaluations must sum to a prescribed \(t\in\mathbb F_p\). Use the keys \(x=s_L(a)\), \(y=t-s_R(b)\). A physical match requires \(x=y\). The input supplies \(m\) readings \(G_L(a),G_R(b)\in\mathbb F_p^m\), which can depend on the prime, side, site and digit. Assume these readings are additive over digits, with written offsets. Include the full cost of the digit programs describing the two physical slices.

We compute a polynomial of degree at most \(mD\) whose roots include every shared key distinguished by any unknown linear combination of the readings with a degree-\(D\) common rational relation. A bounded-rank divided-difference matrix implies such a relation. The last sections give the cost of lifting a named key and a minimum-specific limit on complete sign cubes.

The [exact interval refinement](NATIVE_INTERVAL_REFINEMENT.md) prices a named residue directly on physical words. It gives a deterministic two-sided width bound and an orbit cut on the original energy shell.

## The target polynomial

Compute the space of identities
\[
 P(z)+Q_1(z)G_1+\cdots+Q_m(z)G_m=0,\qquad \deg P,\deg Q_j\le D
\]
on every attained record of both children. A state retains a basis for the evaluations of \(1,z,\ldots,z^D\) and \(G_j,zG_j,\ldots,z^DG_j\). Appending a digit sends \(z\) to \(z+b\) and \(G\) to \(G+v\), preserving this space of functions under pullback. Extend state bases along each legal transition and merge their spans. Take the nullspace of the union of the two terminal row spaces. There are \((m+1)(D+1)\) columns. Distinct physical words at the same key can have different readings.

From a basis of identities form the polynomial matrix \(A(Z)\) of coefficient rows \((Q_1,\ldots,Q_m)\). Find its rank \(h\) over \(\mathbb F_p(Z)\) and a nonzero full-rank minor \(\Delta(Z)\). For \(h=0\) there are no nonzero constant directions in its rational row space. Otherwise \(\deg\Delta\le hD\). List its field roots by taking the gcd with \(Z^p-Z\), computed by modular powering, and factoring this completely split squarefree gcd. For odd \(p\), quadratic-character sampling and gcds suffice in expected polynomial time. A random polynomial of degree less than a current factor's degree has independent uniform values at its roots, giving constant probability of separating any designated pair per trial. Check the linear factors and their product. Fraction-free elimination uses minors of degree \(O(mD)\).

**Coverage.** Suppose a shared pair at \(z\) satisfies \(\theta\cdot(G_L-G_R)\ne0\) for some constant row \(\theta\) in the rational row space of \(A\). Then \(\Delta(z)=0\). Away from those roots, solve for the coefficients of \(\theta\) in the pivot rows using the chosen columns and Cramer's rule. Their only denominator is \(\Delta\). Thus \(\theta\) specializes into the span of the evaluated rows. At a shared key the two equations for each identity have the same constant term, giving \(A(z)(G_L-G_R)=0\). This proves coverage simultaneously for every eligible direction. In particular it covers a common law \(q(Z)\theta\cdot G=P(Z)\) with \(q\ne0\), \(\deg q,\deg P\le D\). If a law fails at \(k\) keys, multiplying by their locator increases its degree by at most \(k\).

## When comparison rank suffices

For an unknown constant \(\theta\) write \(u_i=\theta\cdot G_L(a_i)\) and \(v_j=\theta\cdot G_R(b_j)\). On all affordable records define entries \((u_i-v_j)/(x_i-y_j)\) where \(x_i\ne y_j\). Allow arbitrary values in the other entries. If some completion has rank at most \(r\), one child has at most \(4r+2\) distinct keys or a joint identity exists at \(D=3r+1\).

Take \(r+1\) left rows at distinct keys \(E\). Their dependence gives scalars \(\alpha_i\), not all zero. Form
\[
 q_0(T)=\sum_i\alpha_i\prod_{e\in E,\ e\ne x_i}(e-T),\qquad
 P_0(T)=\sum_i\alpha_i u_i\prod_{e\in E,\ e\ne x_i}(e-T).
\]
Evaluating at a key with nonzero coefficient proves \(q_0\ne0\). Multiplying the dependence by the common denominator gives \(q_0(y)v=P_0(y)\) for every right record outside \(E\).

Take at most \(r\) actual left rows spanning all completed rows and let \(S\) be their distinct keys. For any left record at \(x\notin S\), express its row in this span. At right keys outside \(E\cup S\cup\{x\}\), multiply by \(q_0(y)\), substitute the right relation, and clear \((x-y)\prod_{a\in S}(a-y)\). The resulting polynomial in \(y\) has degree at most \(2r\). With more than \(4r+2\) distinct right keys it vanishes identically. At \(y=x\) only the term from the row at \(x\) survives, yielding \(q_0(x)u=P_0(x)\). Multiply both polynomials by \(\prod_{a\in E\cup S}(T-a)\) to get the joint relation everywhere at degree at most \(3r+1\). The target algorithm uses the degree bound and never constructs the completed matrix.

For one successful mark, at most \(2r+2\) distinct keys carry an informative pair. Subtract \(\operatorname{diag}(x)L-L\operatorname{diag}(y)\) from \(u\mathbf1^\top-\mathbf1 v^\top\) for a rank-\(r\) completion \(L\). The result has rank at most \(2r+2\) and is block diagonal by key equality. Each informative key contributes a nonzero block. The polynomial procedure additionally locates candidates from the input.

## Physical lifts and total branching

Compute a basis of constant directions in the rational row space by imposing the row-space equations on constant unknowns and equating polynomial coefficients. For any such basis direction Cramer's rule gives a common law with denominator \(\Delta\) and numerator degree at most \(hD\). Cancel common factors, writing the fraction \(P/q\). For a root \(z_0\) of \(\Delta\), multiply the defect \(q(z)\theta\cdot G-P(z)\) by the product of \(z-s\) over the other distinct field roots of \(\Delta\). This mark vanishes away from \(z_0\) on both physical children. It has degree at most \(2mD\) in \(z\) and is linear in the readings. A state basis with physical representatives detects a nonzero evaluation and returns its word.

At an informative pair some basis direction distinguishes the two readings. If \(q(z_0)=0\) then \(P(z_0)\ne0\) and both children supply actual witnesses. Otherwise at least one of the two readings differs from \(P(z_0)/q(z_0)\); that side supplies a witness. Joining two witnesses at the same key and prescribed energies is exact. If only one side is exposed, the prescribed opposite fiber still needs pricing. A single marked left record against an identically zero right reading can give a rank-one completion.

Alternatively recurse on the named child targets. Try all splits of the node's exact energy. For each split use a complete small-child list if available, or compute the polynomial list. Search both children at those named targets and verify every assembly. A zero-energy child has one physical choice. With fixed \(B,m,r\), at most
\[
             2(B+1)\max(4r+2,\ m(3r+1),1)
\]
child calls per node suffice, including on unsuccessful branches. Testing whether a side is small needs only the first \(4r+3\) keys. If one minimizing decomposition has a small child list or a distinguishing rank-bounded mark at every mixed node, induction guarantees a completion of its energy. The other visited branches need no rank promise. Outside the hypothesis an unsuccessful search is inconclusive. For polynomial caps and digit-program sizes, depth \(O(\log n)\) gives quasipolynomial total time, including ordinary digit leaves. Trying all positive energies through \(B\) prices a minimum under this hypothesis. The cap is numerical.

On the native range \(p\asymp 2^{n/4}\), a bounded-distance decoder can instead handle the named blocks after \(O(\log\log n)\) splits. Its input includes the specified residue. Repetition against the explicit call budget controls errors. [Block degree and named-target decoder](SPLIT_PRIME_DESCENT.md#the-single-forbidden-root-as-a-sum-of-logarithmically-many-residues) · [Capped distinct-key program](NATIVE_PROJECTIVE_KEY_SEARCH.md#the-first-distinct-residues)

## A test that also prices the opposite child

On the initial even-odd split let \(N=n/2\), \(\eta=\omega^2\), and use \(x=a(\eta)\), \(y=-\omega b(\eta)\). On both sides supply the physical coefficient vector as \(G\). Take full exact-energy child slices so signed negacyclic rotation \(J\) preserves them. Let \(W\) be the computed constant directions. For each basis element obtain a law as above. Compute
\[
 t_0=\dim_{\mathbb F_p}\operatorname{span}\{(J^*)^j\theta:\theta\in W,\ 0\le j<2N\}.
\]
If \(p^{t_0/N}\ge3\sqrt B\) and \(p>2\sqrt B\), each named child through squared energy \(B\) can be solved at this edge.

For each rotation and basis direction, test the single-key residual on the rotated target. A detected word rotates back to an actual lift. If there is no deviation, every lift must have precisely the continued reading at that key, or there is no lift if the reduced denominator has a pole. Thus in the remaining case there are exact values for all the rotated linear readings. Their common homogeneous kernel modulo \(p\) is a cyclic subspace of codimension \(t_0\). The distinct roots of \(Y^N+1\) modulo \(p\) diagonalize \(J\), so this is vanishing at exactly \(t_0\) specified roots. Solve the affine equations modulo \(p\) and lift to an integral coset of the corresponding ideal of index \(p^{t_0}\). Its normalized determinant is \(p^{t_0/N}\). The first canonical destabilizing subspace would be invariant under the irreducible rational rotation, so the ideal is semistable. The named-target decoder therefore applies. A nonzero element in the homogeneous kernel has squared norm at least \(p^{2t_0/N}\) by divisibility of its field norm and the arithmetic-geometric mean. Check the exact energy and original key of any returned word. [Named-target decoding and uniqueness](SPLIT_PRIME_DESCENT.md#the-single-forbidden-root-as-a-sum-of-logarithmically-many-residues)

For an affordable native pair \((a,b)\) with \(a\ne b\), simultaneous invisibility under all rotated directions would put \(a-b\) in that same homogeneous ideal, yet \(0<q(a-b)\le2B\). Thus at least one rotation gives an informative pair, and its target is listed. If \(a=b\), the native equation forces key zero, which can always be added. This is an input-computable sufficient test. A successful rank test on an unrestricted instance at one split does not imply that a minimum is in that budget split.

## Why full sign cubes can defeat the comparison

On a mixed minimum \(f=(a,b)\), all sign assignments at the nonzero coordinates of one child have distinct keys. A coincidence would give a nonzero pure native word by taking half the difference, of squared norm at most the energy of that child, strictly below \(\mu\). Assume the physical slices allow these whole sign cubes. Write \(s_L,s_R\) for their support sizes and suppose \(p>2\sqrt B,\ D+1<p\).

Any additive reading \(u\) on the left cube is affine in its sign variables. Flipping a fixed occupied sign from minus to plus adds a fixed nonzero key increment \(d\) and a fixed reading increment \(c\). If \(q u=P\) on both child spectra, with degrees at most \(D\), then
\[
             P(X+d)q(X)-P(X)q(X+d)-c q(X)q(X+d)
\]
vanishes at the \(2^{s_L-1}\) different keys of the complementary sign choices. This uses the original polynomial equation even at zero denominators. If \(2^{s_L-1}>2D\), the polynomial vanishes identically. Consequently \(P(X)/q(X)-(c/d)X\) is invariant under translation by \(d\). A nonconstant invariant rational function over \(\mathbb F_p\) has degree at least \(p\): a finite pole has an orbit of length \(p\), and a polynomial of positive degree below \(p\) has a nonzero first difference. Our invariant is constant, so the rational law is affine.

On either sign cube, the reading minus that affine law is affine in the signs. If it is nonzero anywhere, it is nonzero on at least half the cube, by pairing signs across a nonzero coefficient, or on the whole cube for a nonzero constant. Every deviation must be at a root of the original denominator, and the keys are distinct. Thus if \(2^{s_L-1},2^{s_R-1}>2D\) there can be no informative comparison at that minimum under a degree-\(D\) scalar law. For a direction in the rational row space of a degree-\(D\) identity system the Cramer degree bound is \(hD\), and the same conclusion holds with \(hD\). The argument allows input-dependent digit functions. A slice that breaks sign symmetry or a reading that couples digits can change this conclusion. No uniform acquisition of such a covering slice is established here.

## Replays

At \(n=8,p=113,\omega=35\) and energy split \((2,3)\), evaluations at three further odd powers of \(\omega\) give 24 distinct keys on the left and 32 on the right. The target polynomial gives nine candidates. The single-key residuals recover both physical witnesses at all eight shared keys. Each pair has energy five, which the independent enumeration verifies is the minimum. At \(p=17,97,337\) the same implementation recovers both ends at all marked first-shell keys; in those three controls the smaller literal list is at least as economical in candidate count.

A separate engineered two-program control at \(p=2^{61}-1\) has \(268{,}435{,}457\) distinct keys on each side. The algorithm receives the programs and the two readings. It returns one candidate and both witnesses without being given the distinguishing linear combination. This tests the large-key algorithmic mechanism on constructed data. The script also compares 50 random programs against enumeration and checks 75 root factorizations. [Reproduce the target and witness checks](../code/experiments/native_loewner_targets.py)
