# Pricing occupied projective prefixes from a parent window

At a conductor rank drop, a projective slope is required through \(t=O_r(\log n)\) digits. Each digit belongs to a potentially exponential residue field. The algorithm below recovers the exact occupied slopes of a parent window on a chosen unit-denominator chart, or detects that a prefix has more than \(K\) children. It uses the same parent transfer with varying polynomial marks. [Rank drop from a named slope](PROJECTIVE_WINDOW_DESCENT.md#one-input-computed-precision-per-rank-drop)

## Required input operation

Write \(A_s=O_F/\mathfrak q^s\) for the unramified local ring at a prime above three, with uniformizer 3 and residue field \(k\) of size \(3^f\). On a finite input window \(C\) let \(u,v\) be additive local readings. We seek every \(u(x)/v(x)\bmod 3^t\) on records with \(v(x)\) a unit. Exchanging coordinates gives another chart. A shortest word has at least one unit coordinate, and the tower can try each denominator position.

The parent must price the module spanned by terminal polynomial evaluations on its records. On an additive digit transfer, lift the two linear maps arbitrarily to \(A_S\) on the integral input generators. At each state store the attained \(A_S\)-module of all monomials in these two readings of total degree at most \(d\). Translation acts by the binomial formula. Concatenating independent compatible records acts bilinearly, so pairs of module generators suffice. Unions use sums of modules. Integer normal forms can compute the module by closing the coordinate rows under multiplication by a ring basis and adjoining the modulus rows. The \(\binom{d+2}{2}\) monomials each have \(f\) coefficients modulo \(3^S\). The extra work per priced transition is polynomial in \(d,f,S\) and input bit length. The parent constraints and number of compatible transitions must also be paid. A total count alone does not provide this operation.

## Exact digit extraction

Consider a known prefix \(\alpha\bmod 3^e\), \(0\le e<t\). For \(1\le j\le e\), let \(C_j\) list all other occupied children at level \(j\) of its length-\((j-1)\) prefix. Each differs from \(\alpha\) first at digit \(j\). Representatives \(\tilde\beta\) can be lifted arbitrarily. Set \(L=eK\), and choose exponents backwards by

\[
 m_h=L+1+\sum_{j>h}(j-h)|C_j|m_j,\qquad
 w=\sum_{j=1}^e(j-1)|C_j|m_j,\qquad m_0=w+L+1 .
\]

Form the weight

\[
       W(U,V)=V^{m_0}\prod_{j=1}^e\prod_{\beta\in C_j}
                                 (U-\tilde\beta V)^{m_j}.
\]

At a matching record the valuation is exactly \(w\). On a unit-denominator record first diverging at level \(h\), one competing factor gains at least \(m_h\) in valuation. The factors at later levels together lose at most \(\sum_{j>h}(j-h)|C_j|m_j\). Earlier factors and the other factors at \(h\) have their matching valuations. The valuation thus exceeds \(w+L\). A nonunit denominator also gives valuation exceeding \(w+L\). At \(e=0\) take \(W=V\).

At precision \(S=\max(t,w+eK+1)\), project the terminal module onto the \(K+1\) polynomial coordinates

\[
                 W(U,V)(U-\tilde\alpha V)^i V^{K-i},
                    \qquad 0\le i\le K .
\]

Coordinate \(i\) of every row is divisible by \(3^{w+ei}\). Divide by that power and reduce modulo 3. The operation is additive on this divisible module, and multiplication by a ring coefficient becomes multiplication by its residue. Its image is exactly the \(k\)-span of the divided record rows.

Every off-prefix row gives zero. At a matching record put \(z=(U-\tilde\alpha V)/(3^e V)\bmod3\). Its divided row is a nonzero scalar times \((1,z,\ldots,z^K)\). If \(s\) distinct next digits occur, the rank is \(\min(s,K+1)\) by Vandermonde. Rank \(K+1\) certifies overflow, and rank zero certifies emptiness. For \(1\le s\le K\), find the monic annihilating polynomial of least degree for these evaluation rows. It equals \(\prod_z(T-z)\), since it must vanish at every occupied digit and that degree-\(s\) product is an annihilator. Factor over \(k\) and append the roots using the same lift convention as in defining \(z\). Digits occurring just once are included.

Higher precision protects divisibility in the terminal module. It imposes no new accuracy requirement on the physical data. The valuation margin and the reduced digit follow from the original prefixes through precision \(t\), even when arbitrary additive lifts beyond \(t\) disperse the records across many new slopes.

## Whole-tree cost

While the learned sibling lists have size at most \(K\), the exponents, \(S\), and all marking degrees are bounded by \((2+t+K)^{O(t)}\). In the backwards recurrence one can bound each cumulative sum of exponents by multiplying the preceding bound by \(O(1+tK)\). There are at most \(1+K+\cdots+K^{t-1}\) prefix tests. At fixed rank, \(t=O_r(\log n)\), quasipolynomial \(K\) and quasipolynomial base transfer cost suffice for the whole search. An overflowing prefix can be marked unresolved. Other prefixes use only complete sibling lists on their own path.

The records can greatly outnumber their slopes. Each emitted slope is priced on the original lattice by the rank-drop theorem. If each necessary tower stage has an affordable parent window retaining a minimum and its path avoids overflow, this gives the bound on total optimization work, including unsuccessful trials. Windows can change after a rank drop. Moving a prefix weight to another relaxation requires every off-prefix record of the new relaxation to obey the sibling lists used to construct that weight. Overflow certifies diversity in the priced relaxation. It supplies no corresponding lower bound on the number of slopes containing an original minimum.

The running time can also depend on the number of actual branching levels. With \(s_j=|C_j|\), the recurrence gives \(m_h\le(L+1)\prod_{j>h}(1+t s_j)\) by backward induction. Unique-child levels have no competing factors. Capping the number of branching levels at \(b\) therefore handles long unique runs at a cost polynomial in \(t\) times \((2+tK)^{O(b+1)}\) and the transfer price. For \(K=1\) the traversal itself is a single chain.

The controlled test over an unramified quadratic ring uses 17 Gaussian pairs, three with nonunit denominators. With \(K=3\) it recovered all seven four-digit slopes using 14 terminal HNF queries and 14,637 raw moment entries per run. With \(K=2\) it returned four slopes and identified the overflowing prefix containing the other three. Three independently changed lifts beyond four digits gave identical answers. The test builds its small terminal module explicitly and mixes the generators before division. [Executable prefix replay](../code/experiments/projective_prefix_moments.py)
