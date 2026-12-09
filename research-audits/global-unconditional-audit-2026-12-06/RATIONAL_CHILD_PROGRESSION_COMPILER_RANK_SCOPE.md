# Rational child progressions and affine rank of bounded source words

Research audit, 2026-12-09. All four FULL private saved-copy reviews by root, proof auditor, Socratic peer and results auditor PASS. All four FULL final repository-copy reviews also PASS; the mathematical body and citations are frozen. This proves a necessary condition for one rational progression to contain a specified collection of source words, not an impossibility for a portfolio meeting one unknown minimum.

## 1. Exact unary compiler

Let \(n\ge2\) be dyadic, \(K=\mathbf Q(\zeta_{2n})\), \(R=O_K\), and let \(p\equiv1\pmod{2n}\) be an odd prime. Write \(a\in\mathbf F_p\) for a primitive \(2n\)-th root and \(P=(p,\zeta-a)\). Let \(J\subset K\) be a nonzero fractional ideal with \(J\otimes\mathbf Z_p=R\otimes\mathbf Z_p\). Suppose the unary compiler supplies \(A\in K^\times\) with \(AJ=P\). There is no height bound on \(A\).

An original affine source is \(r+J\). Choose an actual integral pole word \(z_0\in R\), \(z_0(a)=b\), and use \(z(x)=z_0+A(x-r)\). Thus every original source word maps to that pole. A written integer \(d\ge1\), prime to \(p\), clears the source: \(dr\in R\) and \(dJ\subset R\). All reductions below are defined; integral sources take \(d=1\).

For \(z=u(\zeta^2)+\zeta v(\zeta^2)\), its odd-child reading is \(v(a^2)\). Let \(\tau\zeta=-\zeta\). Since \(A(x-r)\in P\), evaluation of its even/odd decomposition at \(a,-a\) gives
\[
 v_{A(x-r)}(a^2)=-\frac{A(-a)}{2a}(x-r)(-a).
 \tag{1}
\]
Here \(A(-a)\ne0\): \(J_p=R_p\) and \(AJ=P\) make \(A\) a unit at the distinct prime \(\tau P\). The compiled reading therefore has the form
\[
 s(x)=\beta+\gamma x(-a),\qquad
 \gamma=-A(-a)/(2a)\in\mathbf F_p^\times .
 \tag{2}
\]
The constant \(\beta\) includes \(z_0,r\). Changing the unary compiler at fixed \(p,a,J\) changes this common scalar and affine constant, not projective ratios of original step readings. The following bound is uniform over the split root and these constants.

## 2. One progression and an integer relation

Fix any base \(s_0\in\mathbf F_p\), steps \(g_1,\ldots,g_k\in\mathbf F_p\), and integer bounds \(1\le T_0<p\), \(T_i\ge1\). They may depend arbitrarily on the input and compiler. A word is captured if integers exist with
\[
 0<|h|\le T_0,\quad |t_i|\le T_i,\qquad
 h(s(x)-s_0)=\sum_{i=1}^k t_i g_i\pmod p.
 \tag{3}
\]
Put \(V=T_0\prod_iT_i\). Suppose \(q>k+1\) affinely independent words \(x_1,\ldots,x_q\in r+J\) are captured, and \(\max_\eta|\eta(dx_j)|\le H_0\), where \(H_0\ge1\). Affine independence is over \(\mathbf Q\): a rational relation with coefficient sum zero must be the zero relation. Necessarily \(q\le n+1\).

Choose one witness \(h_j,t_{ij}\) per word and form the integer \((k+1)\)-by-\(q\) matrix with rows \((h_j)_j,(t_{1j})_j,\ldots,(t_{kj})_j\). Set
\[
 L=1+\left\lceil\big((3q)^{k+1}V\big)^{1/(q-k-1)}\right\rceil .
 \tag{4}
\]
For vectors in \(\{0,\ldots,L\}^q\), row \(i\) has at most \(2qT_iL+1\le3qT_iL\) images, with \(T_0\) used for the first row. There are at most \((3q)^{k+1}VL^{k+1}<L^q\) image tuples. Pigeonhole gives a nonzero integer kernel vector \(v\) with \(\|v\|_\infty\le L\). Row independence is unnecessary.

## 3. Field-norm obstruction

Set \(c_j=h_jv_j\). Every \(h_j\ne0\), so \(c\ne0\), while \(\sum_jc_j=0\). Affine independence gives \(w=d\sum_jc_jx_j\in R\setminus\{0\}\). Multiply the captured congruences by \(v_j\) and sum. All step terms and the common affine constant cancel. Equation (2), \(p\nmid d\), and \(\gamma\ne0\) imply \(w(-a)=0\), hence \(p\mid |N_{K/\mathbf Q}(w)|\). Every embedding satisfies \(|\eta w|\le qT_0LH_0\). Thus necessarily
\[
                       p\le(qT_0LH_0)^n.
 \tag{5}
\]
No randomness, short integral lifts of steps, or independence from the source is assumed. A nonzero field norm supplies the restriction, not a count of possible residue labels. Individual unknown denominators are handled without scanning them.

## 4. Tall-prime consequence and scope

Let \(s=k+1<q\le n+1\). Suppose constants \(A_0\ge0,\epsilon>0\) satisfy
\[
 \log T_0\le(1-\epsilon)\log p/n,\qquad
 \log V\le A_0s\log p/n.
\]
A feasible denominator bound already forces \(\epsilon\le1\). Since \(L\le3((3q)^sV)^{1/(q-s)}\), equation (5) implies
\[
 \left(\epsilon-\frac{A_0s}{q-s}\right)\log p
 \le n\log(3qH_0)+\frac{ns\log(3q)}{q-s}.
 \tag{6}
\]
If \(q>s+A_0s/\epsilon\), the left coefficient is positive. Taking \(p\) above this explicit threshold prevents \(q\) affinely independent house-bounded source words from fitting the progression. Under that threshold condition the affine rational dimension of the captured part of the house-\(H_0\) source is at most \(q-2\), with the empty case harmless. For fixed \(A_0,\epsilon\), choosing \(q=O(k+1)\le n+1\) gives an \(O(k+1)\) bound. Taking \(q=n\) gives the whole-basis restriction when \(\epsilon>A_0(k+1)/(n-k-1)\).

All bounds have polynomial binary length in the written source chart, \(n,k,\log p,\log T_i,\log H_0\), and the stated rational constants. Integer powering and root comparisons suffice for (4) and (5); (6) is an analytical consequence. There is no algorithmic enumeration of denominator values, residue labels, or source words. The conclusion is a necessary condition, not an algorithm to acquire the affine span of captured words.

This does not prohibit a quasipolynomial portfolio of input-dependent progressions from containing one minimizing word or its orbit. It neither proves that minima occupy large affine rank nor prices finding a small affine set that contains one. Multiple tracks, small-subfield denominators, and source/compiler changes invalidating the written height or local-unit hypotheses are outside the statement. Sparse odd-child sections in an acquired dictionary remain a valid positive case of the progression reader.

## 5. Relation to the supplied-progression reader

The concurrent unbundled manuscript RATIONAL_PROGRESSIONS_OF_CHILD_SYNDROMES.md, at workspace path research-audits/dyadic-single-row/RATIONAL_PROGRESSIONS_OF_CHILD_SYNDROMES.md, fully audited 40-line version SHA256 bb08c3820751bc46058934752b6fcf4f33195b1c46ece3b4914b1d3a2c05e1ff, already gives scaled-lattice search, measured affine-CVP rank, rational-denominator handling and valid original-pole readout for a supplied progression. Its subsequent extensions are not used here. This note adds the elementary original-source/compiler constraint (1)–(6); it does not reprove that reader or supply its missing minimum-coverage bank. The unary ideal equality \(AJ=P\) is an explicit input, so no prime sampler or compiler existence theorem is an operative dependency.

Author FULL final repository-copy readback through(6), Sections1--5: PASS. All four FULL private and final repository-copy reviews, plus the exact README integration review, PASS. No mathematical execution is used.
