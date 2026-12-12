# Finding shortest vectors by packing bases of integer measurements

Alexander Kolpakov

Let \(G\) be a positive rational Gram matrix on \(\mathbb Z^D\), and let \(\mu\) be its squared minimum. In a basis with a symmetric diagonally dominant Gram, a deterministic polynomial-time algorithm recovers the entire shortest shell. Both signs of the off-diagonal entries are allowed, including frustrated cycles. For an arbitrary written Gram the same operation has a measurable running-time parameter. High-minimum self-dual lattices force that parameter to be large.

## From a packing to actual shortest words

Take spanning nonzero integral row functionals \(a_e\) with rational capacities \(c_e>0\) and \(Q=\sum_e c_e a_e^ta_e\preceq G\). Pack sets \(B\) of \(D\) independent rows. The masses \(p_B\ge0\) must satisfy \(\sum_{B\ni e}p_B\le c_e\). Write \(s=\sum_Bp_B>0\). For every integer word \(x\),
\[
 \sum_Bp_B\|A_Bx\|_2^2\le x^tQx\le x^tGx .
\]
At least one packed basis gives an **integer** reading vector of squared length at most \(x^tGx/s\). For each basis, enumerate integer readings \(y\) in order of squared length, solve \(A_Bx=y\) exactly, discard fractional and zero answers, and compare original energies. After grade \(k\), a current incumbent \(b<(k+1)s\) proves the entire first shell has been found, including all ties. A basis may have determinant larger than one. The integrality check enforces its exact image. There are at most \((2D+1)^k\) readings through grade \(k\), since their integer \(\ell_1\) lengths are at most \(k\).

The optimal mass \(\nu\) has the classical matroid-strength formula
\[
 \nu=\min_{F:\,r(F)<D}\frac{\sum_{e\notin F}c_e}{D-r(F)}.
\]
Here \(F\) can be taken to be a flat, the rows in their rational span. The dual LP minimizes \(c\cdot z\) for \(z\ge0\) and every basis of \(z\)-weight at least one. With \(F_t=\{e:z_e\le t\}\), the greedy minimum basis has weight \(\int_0^\infty(D-r(F_t))dt\); integrating the numerator gives \(c\cdot z\). Conversely a scaled complement indicator of any deficient flat is dual feasible. Greedy minimum-weight basis gives exact dual separation. Rational LP optimization with primal recovery produces an optimal packing on at most the number of rows of bases in polynomial bit time. The finite algorithm below also suffices.

## Signed edges and pins

For diagonally dominant \(G\), use row \(e_i+\operatorname{sign}(G_{ij})e_j\) of capacity \(|G_{ij}|\) for each nonzero off-diagonal entry \(i<j\). At vertex \(i\), add pin \(e_i\) of capacity \(G_{ii}-\sum_{j\ne i}|G_{ij}|\) if positive. These rows give \(Q=G\).

The zero equations of a flat identify coordinates up to sign on each connected component. A component with a pin or an inconsistent signed cycle is zero. Each remaining component contributes a freely chosen integer and an integral vector of signs supported on that component. The resulting \(m=D-r(F)\) vectors have disjoint supports. Each costs at least \(\mu\). Summing their energies charges any outside edge at most four times its capacity, even when both endpoints lie in the same component with conflicting signs. A pin contributes at most its capacity. Hence
\[
 m\mu\le4\sum_{e\notin F}c_e,\qquad \nu\ge\mu/4 .
\]
Any packing with mass strictly greater than \(4\nu/5\) recovers every minimum through integer reading grade four. The readings have at most four unit entries or a single entry of magnitude two. The factor four is attained for \(M(x_1-x_2)^2+M(x_2-x_3)^2+c(x_1+x_3)^2\), \(M>4c>0\). There is a unique basis of mass \(c\), and its optimum has squared cost \(4c\).

## A finite construction of the packing

Let \(E\) be the number of rows. Start with \(\theta=\sum c_e/D\ge\nu\) and decrease it by a factor \(32/33\) per trial. Discard rows with \(c_e<\theta/(32E)\). If \(\nu\ge33\theta/32\), the remaining rows support a packing of mass \(\theta\). In the strength formula take the closure of a remaining flat in the original matroid. Every positive rank deficit is at least one and deleted capacity totals at most \(\theta/32\). This also proves full rank after deletion in that case.

On retained rows set \(a'_e=\min(1,c_e/\theta)\), start prices \(w_e=1\), and put \(\eta=1/(1024E)\). Choose a minimum-weight basis for costs \(w_e/a'_e\). If there is no basis or its cost exceeds \(\sum w_e\), abandon this trial. Otherwise record it and multiply its row prices by \(1+\eta/a'_e\). A mass-\(\theta\) packing gives a distribution of mean cost at most \(\sum w_e\), so this trial continues when the stated sufficient condition holds. After \(T=32768E\lceil\log_2(2E)\rceil\) steps total price is at most \(E\exp(\eta T)\). The price of a row used \(m_e\) times is at least \(\exp(32\eta m_e/(33a'_e))\), since \(\eta/a'_e\le1/32\). Consequently \(m_e/T\le(33/32)^2a'_e\). Equal mass per occurrence gives a verified total \(s=\min_{m_e>0}Tc_e/m_e\ge(32/33)^2\theta\). This inequality can be tested early. When \(\theta\) first crosses \(32\nu/33\), its value exceeds \((32/33)^2\nu\). Thus the first accepted trial has mass at least \((32/33)^4\nu>4\nu/5\). The number of trials is polynomial in written bit length, since any one basis gives \(\nu\ge\min c_e\). The rational products have polynomial bit length.

## Applying the search to arbitrary written Grams

Set \(A=G+\operatorname{diag}(\max(0,\sum_{j\ne i}|G_{ij}|-G_{ii}))\). It is positive and diagonally dominant, with \(A\succeq G\). Find \(\kappa\ge1\) with \(A\preceq\kappa G\) by doubling and exact positive-semidefinite tests. The rows of \(A/\kappa\) give a valid lower form with optimal packing at least \(\mu(G)/(4\kappa)\). The approximate packing suffices through \(\lfloor5\kappa\rfloor\). The total cost for \(D\ge2\) is \(D^{O(\kappa)}\operatorname{poly}(\beta)\), including setup, fractional and unsuccessful readings, and exact physical verification. A sharper comparison in any computed unimodular basis can be verified the same way. One shortest word can alternatively be obtained by running ordinary exact SVP in parallel at \(2^{O(D)}\operatorname{poly}(\beta)\) cost.

Let \(\mu^\#=\min_{0\ne z\in\mathbb Z^D}z^tG^{-1}z\). Trace against \(G^{-1}\) gives \(D\ge\mu^\#\sum c_e\). Each basis uses \(D\) rows, so \(s\le1/\mu^\#\) for **every** integral-row packing of this kind, in every basis. On the canonical self-dual unary examples with \(\mu=\Omega(D)\), the uniform grade bound \(\mu/s\) is at least \(\Omega(D^2)\). This precludes a logarithmic-distortion signed diagonally dominant chart on those inputs. An individual minimum may nevertheless have very sparse readings; acquiring a basis that guarantees this on arbitrary inputs remains open. Interlocutor's separate argument treats affine strides and nonlinear integer readings with bounded list size. [Canonical ideal-class estimates](../../IDEAL_CLASS_MINIMUM.md) · [Affine and nonlinear measurement bounds](SIGNED_ROW_AFFINE_AND_NONLINEAR.md)

## Controls and related work

An indecomposable example on two tracks with negacyclic shift \(J\) on each has energy \(5\|x-y\|^2+\|x-Jy\|^2+\|x\|^2+\|y\|^2\). At dyadic track length \(n\ge2\) every diagonal is seven. An unaligned pair costs at least six. An aligned pair costs \(2\|z\|^2+\|(1-J)z\|^2\), with minimum four precisely at signed axes, since the nonzero difference has even coefficient sum. Thus there are \(2n\) shortest words. Each coordinate axis has energy seven, below twice the minimum, so belongs to one factor in any integral orthogonal decomposition. Their nonorthogonality graph is connected. Its signed cycle is inconsistent under coordinate sign changes. The example has ring rank two. [Executable search and finite controls](../../../code/research-audits/dyadic-single-row/signed_row_basis_search.py)

Run `python3 -B research-audits/dyadic-single-row/signed_row_basis_search.py` from the workspace root (Python with SymPy). The executable also exposes `shortest_shell(G, comparator=None)` for other rational inputs. It checks greedy candidate packings first. If a packing of mass \(s\) already has a written incumbent \(b<5\kappa s\), the stopping test reaches the required grade bound directly. This avoids expensive exact rational price iterations on several small inputs. The general finite construction remains available when these checks fail.

| Control | Written dimension | Squared minimum | Signed minimizers | Last reading grade |
|---|---:|---:|---:|---:|
| Two-track example above | 8 | 4 | 8 | 1 |
| Adjacent shear of the unary form \(3I-J-J^t\) | 4 | 3 | 8 | 3 |
| Nonadjacent shear of the same unary form, \(\kappa=4\) | 4 | 3 | 8 | 6 |
| Sharp signed triangle, \(M=9,c=1\) | 3 | 4 | 2 | 4 |

For an independent check, take the 32 matrices \(I+C^tC\) where the nine entries of \(C\) in row order are drawn using Python's `random.Random(seed).choice([-1,0,1])` at seeds 0 through 31. Divide the odd-seed Gram matrices by seven. The reference search enumerated every nonzero word of ordinary squared length at most the smallest diagonal before scaling. All 32 full shells agreed, with largest packed reading grade three. These small examples check correctness of the implementation and the comparator fallback.

Cong, Xu and Zhao bound the least weighted cocircuit support by twice the fractional packing strength for quasi-graphic matroids, including frame matroids. A cocircuit complement is a flat of corank one. Its primitive signed-cluster normal reads only 0, ±1 or ±2 on every row, so that earlier bound already yields a polynomial shortest-shell search through grade eight with an optimal packing. The direct component argument above sharpens eight to four, and the triangle attains four. Signed-graph tension lattices and ordinary unsigned cut algorithms also precede this application. The constrained affine problem has a different complexity even on unary inputs with a known homogeneous first shell. [Cong, Xu and Zhao](https://arxiv.org/abs/2611.19447) · [Chen and Wang](https://doi.org/10.1016/j.ejc.2008.01.022) · [Ordinary cut and finite-index search](../../MIDPOINT_FACET_SEARCH.md) · [Affine signed dominance](AFFINE_SIGNED_DOMINANCE_LIMIT.md)
