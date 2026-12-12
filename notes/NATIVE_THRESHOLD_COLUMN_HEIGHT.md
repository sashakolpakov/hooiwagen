# Height of fundamental dependencies in native threshold kernels

Let \(n\) be dyadic, \(X^n=-1\), and \(P=\{f\in\mathbb Z[X]: f(\omega)=0\bmod p\}\) in the coefficient lattice of \(\mathbb Q(X)\), where \(\omega\) has order \(2n\). A common input-only construction uses an integer row \(a\) congruent componentwise to \(c(1,\omega,\ldots,\omega^{n-1})\bmod p\), for some \(c\ne0\bmod p\). Its rotated rows give a rational matrix including \(a\), so its integer kernel lies in \(P\). This includes thresholds obtained by subtracting multiples of \(p\) from the coordinate representatives. The results below apply to any rational matrix with the same kernel-containment property.

## Coordinate deletion and primitive dependencies

Delete any set of columns, work in the remaining physical coordinates, and let \(r\) be the new row rank. Keep independent rows and choose any invertible column basis \(A_I\). When there are more than \(r\) columns, an extra column \(A_j\) gives a fundamental relation
\[
                 f_j=D_j,\qquad f_I=-D_j A_I^{-1}A_j,
\]
with all other entries zero. Here \(D_j\) is the least positive common denominator of that column of \(A_I^{-1}A\). The corresponding vector in the original coordinates is nonzero, belongs to \(P\), and is supported on at most \(r+1\) sites. Its squared length is
\[
                     D_j^2(1+\|A_I^{-1}A_j\|_2^2)\ \ge\ \mu(P).
\]
The same test holds after arbitrary invertible rational row operations. In particular, if the basis-normalized matrix has entries in \(\{0,1,-1\}\), then \(\mu(P)\le r+1\). Thus when the native minimum exceeds \(e+1\), a threshold family with at most \(e\) equations cannot be made totally unimodular by deleting physical coordinates while retaining a nonzero kernel. Testing extra rows for consistency or varying the source threshold does not affect this bound.

## A stronger obstruction at almost all hard primes

Fix a support bound \(s=s(n)\) that is polylogarithmic in \(n\), and set \(H=2^{\lfloor6n/(25s)\rfloor}\). There are at most \((s+1)n^s(2H+1)^s=2^{(.24+o(1))n}\) nonzero words with support at most \(s\) and coefficient height at most \(H\). A word in this family has nonzero field norm of magnitude at most \((sH^2)^{n/2}\), by Parseval and AM–GM. Each such norm has at most \(2\log_2(sH^2)\) distinct divisors among primes in \([2^{n/4},2^{1+n/4})\). Thus at all but \(2^{(.24+o(1))n}\) primes in the hard interval, uniformly over all the distinguished roots, **every** nonzero native word on at most \(s\) sites has coefficient height greater than \(H\). There are \(2^{n/4-o(n)}\) primes in the relevant split progression. [Hard-prime and norm count](RAMIFIED_BLOCK_TRANSFER.md#a-single-congruence-with-linear-minimum)

Apply this at \(s=r_{\max}+1\), where \(r_{\max}\) bounds the ranks of all searched threshold matrices. On those primes every primitive fundamental relation of every nontrivial residual kernel, after any physical column deletions and for every column basis, has height greater than \(2^{\lfloor6n/(25s)\rfloor}\). In particular a quasipolynomial numerical coefficient bound for these relations is unavailable for polylogarithmic \(s\).

The same restriction extends to sparse coordinate changes. Let an injective integral map into the original physical lattice have at most \(s_0\) nonzeros per column and coefficient height \(H_0\). Suppose a residual system on those new coordinates has integer kernel mapping into \(P\). The image of a normalized dependency has support at most \(s_0(r+1)\) and height at most \((r+1)H_0 H_1\), where \(H_1\) bounds its primitive coefficients. Apply the same count with \(s\ge s_0(r+1)\). At polylogarithmic \(s_0,r\) and quasipolynomial numerical \(H_0,H_1\), this excludes all such charts with nonzero kernel at almost all hard primes. A coordinate change with genuinely dense images falls outside the counting argument. If its linear operator has squared Euclidean norm at most \(L\), a totally unimodular normalized residual still implies \(\mu(P)\le L(r+1)\), since the fundamental dependency in the new coefficients has squared length at most \(r+1\). Its original physical metric must still be priced.

For comparison, a small numerical bound on common integral row heights would give a complete exact residual solver in the original physical coordinates. If the normalized matrix can be cleared to integer entries of magnitude at most \(H_2\), a word of squared length at most an integer \(B\) has \(\ell_1\)-norm at most \(B\). Each partial row sum stays in \([-H_2B,H_2B]\). Track the \(r\) partial sums, energy and a nonzero flag, retaining one backpointer per state. This costs \(O(n(B+1)(2\lfloor\sqrt B\rfloor+1)(2H_2B+1)^r)\) transitions. The prime barrier above explains why this direct solver cannot be assumed affordable on the threshold rows of the hard family.

## Finite check

At \(n=8,p=881,\omega=767\), the replay builds each of the nine step thresholds from the powers of the native root. For row counts one, two and four it uses the corresponding signed rotations of the integer threshold row. It exhausts all invertible full-size column bases and their fundamental dependencies. It also audits an integer nullspace basis for each coordinate subset through one more than the row count, including deletion patterns that reduce rank. Every primitive dependency belongs to the original native ideal. The independent first-shell count gives 16 minima at squared length seven, and every tested residual rank has the obstruction \(\mu(P)>r+1\). The minimum fundamental coefficient heights at the three ranks are five, four and two. The replay checks the certificate on this previously studied input. [Exact replay](../code/experiments/native_threshold_column_height.py)
