# Batched parent queries for exact path-Gram separation

Alexander Kolpakov

Let \(G\) be a binary-encoded integral positive definite tridiagonal Gram of dimension \(D\), and \(d\in\mathbb Q^D\) a written offset. The problem is to return the two cheapest distinct \(x\in\mathbb Z^D\) for \((x+d)^{\mathsf T}G(x+d)\), counting tied words separately. At \(d=0\) the second word is an exact shortest vector. Each interval is split at one pivot. For a subset \(S\), write \(G_S=G_{S,S}\) and define
\[
 \Lambda_S=G_{S,*}\mathbb Z^D,\qquad M_S=G_S\mathbb Z^S,\qquad
 h_S=[\Lambda_S:M_S],\qquad h_\varnothing=1 .
\]
The same definition applies to a disconnected union of two child intervals.

**Theorem.** For a node \(I\) with pivot \(j\) and \(J=I\setminus\{j\}\), given the two child tables, all \(h_I\) parent queries are answered together in
\[
                  (h_I+h_J)\operatorname{poly}(D,\text{written bits})
                                                                    \tag{1}
\]
bit operations. Here \(h_J\) counts jointly attainable child keys. The bound includes group discovery, failed comparisons and reconstruction of two distinct witnesses at each key. Summing (1) over a tree prices the entire algorithm, including singleton pivots. For optional terminal solvers their work is added separately. The best tree for the count in (1) can be selected by interval dynamic programming on all pivot choices using HNF indices before any large table is built.

## Attainable keys and pivot cycles

Reduce rational centers componentwise modulo \(\mathbb Z^S\), using representatives in \([0,1)^S\). The centers for \(S\) form the coset
\[
 {\cal C}_S=G_S^{-1}\big((Gd)_S+\Lambda_S\big)\pmod{\mathbb Z^S}.       \tag{2}
\]
Indeed, fixing exterior integers to \(x_{S^c}\) gives center \(d_S+G_S^{-1}G_{S,S^c}(d_{S^c}+x_{S^c})\). The internal columns of \(G_{S,*}\) change (2) only by integers. Smith or Hermite reduction of \(M_S\subset\Lambda_S\) gives the residue ranges and representatives. Enumerate the mixed-radix tuples once to list exactly \(h_S\) keys. The empty subset has a single empty key and one empty witness.

For a parent center \(c\) set
\[
 a=G_J^{-1}G_{J,j},\quad P=\min\{v\in\mathbb Z_{>0}:va\in\mathbb Z^J\},
 \quad \alpha=1/(G_I^{-1})_{jj},\quad u(c)=c_J+a c_j .
\]
For \(J=\varnothing\), take \(a\) empty and \(P=1\). The integer \(P\) is the lcm of the reduced coordinate denominators. With \(x_j=t\) the local objective is exactly
\[
 \alpha(t+c_j)^2+
 (x_J+u(c)+at)^{\mathsf T}G_J(x_J+u(c)+at).                         \tag{3}
\]
The matrix \(G_J\) is block diagonal in the two children. For any parent key, the attainable joint child keys are the \(P\)-cycle of \(u(c)\) under addition of \(a\). The union over parent keys is precisely \({\cal C}_J\). Indeed, let \(\pi:\mathbb Z^I\to\mathbb Z^J\) delete the pivot. Then \(G_Ju(c)=\pi G_Ic\) and \(\pi\Lambda_I=\Lambda_J\). Integer changes of the parent representative change \(u(c)\) by \(\mathbb Z^J+\mathbb Za\); the entire cycle is present in (3).

Compute a rational HNF basis of \(\mathbb Z^J+\mathbb Za\) by clearing denominators. For each listed parent key reduce \(u(c)\) modulo this common lattice to classify its cycle. Reduction can use coordinates in that basis modulo one. For each distinct group select a seed \(e\) equal to one member's \(u(c)\). Build a single dictionary of the reduced joint keys \(\eta_r=\{e+ra\}\), \(0\le r<P\), and their indices. Look up the reduced \(u(c)\) of every parent in its group's dictionary, obtaining \(r_0(c)\). Across all groups exactly \(h_J\) dictionary entries are generated and there are \(h_I\) lookups. Ordered dictionaries give deterministic costs.

## One quadratic envelope per cycle

For each \(r\) look up the two child tables at the respective restrictions of \(\eta_r\). Of the at most four combined witnesses retain the cheapest two distinct pairs. Call their costs \(w_{r,k}\), retaining fewer when \(J\) is empty. These are the first two over all child solutions: a pair involving a third choice in one component already has two alternative pairs at no greater cost using the other component unchanged. The costs apply unchanged to every integer translate of \(\eta_r\).

For a given parent put
\[
 m=\left\lfloor\frac{r_0(c)-c_j}{P}\right\rfloor,\qquad
 \xi=r_0(c)-c_j-mP\in[0,P).
\]
For each integer \(v\), the pivot \(t=r-r_0(c)+(m+v)P\) has child key \(\eta_r\) and \(t+c_j=r+vP-\xi\). Keep the following functions on \([0,P)\), with an identity for every triple \((r,v,k)\):
\[
 w_{r,k}+\alpha(r+vP-x)^2,\qquad v\in\{-1,0,1\}.                      \tag{4}
\]
For each fixed \(r,k\) the two nearest copies of \(r+P\mathbb Z\) to any such \(x\) can be chosen among these three, since \(-1<(x-r)/P<1\). Two different retained pivot values give different physical words. At a fixed pivot the retained child witnesses are distinct. Thus the two cheapest distinct identities at \(x=\xi\) give the first two physical words, even if several identities tie there. Recover an unreduced child word by subtracting \(u(c)+at-\eta_r\) from its stored integer coordinates. At the root also subtract the original integral shift \(d-\{d\}\) if the written center was reduced.

Subtract \(\alpha x^2\) in (4). The remaining functions are rational lines, at most \(6P\) per group. Build a balanced binary tree on their identities. Each tree node stores its lines' lower envelope with an attaining identity. An envelope can be constructed by sorting slopes, discarding parallel duplicates within that node only, and scanning rational intersection abscissas in order, removing redundant lines. Endpoints may choose either adjacent attaining identity. This takes \(O(P\log^2(2P))\) rational operations over the whole tree. A binary search of the root envelope supplies a first identity. The sibling subtrees along the path to that identity's leaf partition all other identities. Query their envelopes and take the least value returned. This obtains a second distinct identity in \(O(\log^2(2P))\) operations per parent query, including the case of identical lines with distinct witnesses. No preference among all tied minimizers is required. This uses the classical one-dimensional quadratic distance transform at rational query points. [Felzenszwalb and Huttenlocher, Section 2](https://www.theoryofcomputing.org/articles/v008a019/)

Summing the construction costs counts \(h_J\) phase entries once; summing the queries counts \(h_I\) parents once. Every index and \(P\) has polynomial bit length by the minor bounds on the input, as do rational centers, HNF reductions and \(\alpha\). The first two subproblem witnesses at a reduced center cost at most the larger of the two explicit costs at integer coordinates \(0,e_1\) when the dimension is positive. The determinant lower bound for the smallest eigenvalue of the positive integral principal Gram then bounds their coordinate bit lengths polynomially. Candidate pivot positions, translated witnesses, intercepts and line intersections are formed from these quantities by a polynomial number of ordinary rational operations of bounded degree, or by repricing stored witnesses with the original principal Gram. Sorting, backpointers and membership checks have the bit cost in (1).

## Comparison with separate parent scans

The exact repeat factor in a separate \(P\)-scan at each parent follows by projection. We have \([\pi M_I:M_J]=P\), since the pivot contributes one extra column \(G_{J,j}\) to the columns of \(G_J\). The lattice index formula for \(\pi\) gives
\[
                 h_I P=h_J\,[\Lambda_I\cap\mathbb Z e_j:
                                      M_I\cap\mathbb Z e_j].             \tag{5}
\]
When \(G\) is unimodular, \(\Lambda_S=\mathbb Z^S\) for every \(S\), so \(h_S=\det G_S\). Then \(h_J\) is the product of both child orders and the last factor in (5) is the order of \(e_j\) in \(\mathbb Z^I/G_I\mathbb Z^I\).

For example, for \(m\ge2\) the integral path Gram
\[
 \begin{pmatrix}1&m&0\\m&m^2+1&m\\0&m&m^2+1\end{pmatrix}
\]
is the square Gram of an upper unitriangular bidiagonal matrix. At \(I=\{2,3\}\), \(j=2\), we have \(h_I=m^4+m^2+1\), \(P=h_J=m^2+1\). The fixed node takes \(O(m^4\operatorname{poly}(\log m))\) bit time by (1), compared with \(\Theta(m^6)\) separate parent-residue transitions. This example concerns that node in the specified tree.

The algorithm still explicitly fills each attainable parent key. On an integral unimodular input of minimum \(\mu\), every interval of size \(k\) has \(\det G_I\ge(\mu/k)^k\) by the Hermite bound on its sublattice. For \(\mu=\Omega(D)\), a tree with leaves smaller than \(\mu/4\) contains an interval between \(\mu/4-1\) and \(\mu/2\) by following the larger child until the latter cutoff. Its parent table alone is exponential in \(D\). More selective conditional evaluation or a compressed representation of that table would require a further operation. [Polynomial-bit path charts](POLYNOMIAL_BIT_PATH_CHARTS.md)

## Bounded exact replay

Four fixed examples exercised the rational-cycle HNF, rational slope hulls, sibling queries for a distinct second line, and integer witness translations. The batched implementation compared the two stored words at every local key with exhaustive enumeration in the inverse-Gram coordinate box. Each root also agreed with the separate periodic-recursion implementation. [Batched replay](../../../code/research-audits/dyadic-single-row/check_periodic_path_envelopes.py) · [Direct and periodic reference checks](../../../code/research-audits/dyadic-single-row/check_periodic_path_separators.py) · [Basic periodic solver](PERIODIC_PATH_SEPARATOR_SEARCH.md)

| Fixture | Root grades | Parent queries | Joint phases built | Separate parent-residue scans |
|---|---|---:|---:|---:|
| Half-integer pivot | \(1/2,\ 1/2\) | 1 | 1 | 1 |
| Tied children in the three-dimensional cube | \(3/4,\ 3/4\) | 3 | 3 | 3 |
| Bidiagonal shear \(m=2\) | \(137/720,\ 353/720\) | 27 | 27 | 131 |
| Two distinct reusable cycles | \(77/240,\ 113/48\) | 21 | 21 | 62 |

All 52 local two-word checks and four root comparisons passed. Eight local queries had tied grades, including four where the two selected identities had identical line equations. The last fixture reused two separate nontrivial cycles in the same interval. The reported phase and scan counts are exact combinatorial counts for these fixed trees. The replay used Python with SymPy 1.14 and finished within its 45-second limit.
