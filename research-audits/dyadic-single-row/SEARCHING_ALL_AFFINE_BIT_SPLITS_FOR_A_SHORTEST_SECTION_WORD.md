# Searching all affine bit splits for a shortest section word

There is a way to search simultaneously over every recursive binary decomposition of the power-basis index set obtained by imposing affine bit equations. The next equation may differ between the two children, and the algorithm may use a different decomposition to exclude each possible support size. One table suffices. Its input is a written lattice, rational Gram and rational coordinate chart, with a leaf for each index and an ordinary coordinate space of rank at most \(b\) per leaf. Its output is a test certifying exact shortest words in the original lattice. It applies in particular to power-of-two cyclotomic coefficient cubes and to charts obtained from a marked Gram. Intermediate coordinate pieces need not carry the mark.

Index \(M=2^l\) leaves by the vectors of \(\mathbb F_2^l\), for instance the binary digits of the exponent of the cyclotomic generator. A fixed number of track indices can be included as extra bits, padding unused leaves. Treat coordinates on a padded leaf as identically zero. All calculations with the actual quadratic form and lattice use characteristic zero. The bit field indexes sets of coordinates only.

## The support table

For an affine cell \(V\subseteq\mathbb F_2^l\), define \(q_V\) by restricting the original form to its coordinate space with the other coordinates set to zero. Denote by \(L_V\) the projection of the whole lattice onto these coordinates. At a leaf, compute a positive lower bound \(m_i\) for every nonzero \(q_i\) on \(L_i\). An exact shortest-vector computation in at most \(b\) coordinates supplies the sharp bound. If the projected lattice is zero its positive entry is infeasible. Use zero cost for empty support everywhere.

For each affine hyperplane cut \(V=V_0\sqcup V_1\), compute a rational \(0\le\rho<1\) bounding the absolute cross pairing in units of \(\sqrt{q_{V_0}q_{V_1}}\). Any such upper bound is verified by a positive semidefinite test on the block matrix with diagonal entries \(\rho G_{00},\rho G_{11}\) and the original cross blocks. Positive definiteness gives a strict bound below one after removing zero-dimensional pieces. It can be found by bisection with polynomial bit precision, even for an ill-conditioned rational form: rational bounds on the ordinary smallest and largest eigenvalues of the positive Gram give \(1-\rho_{\rm true}\ge\lambda_{\min}(G_V)/\lambda_{\max}(G_V)\) by diagonal block normalization. Any extra requested polynomial number of precision bits can be used. Both the quality of the table and the conclusions below refer to the verified bounds actually used.

For \(a,b>0\) put

\[
 H_\rho(a,b)=\min_{A\ge a,\ B\ge b}
          (A+B-2\rho\sqrt{AB}).
\]

For \(a\ge b\) this is \((1-\rho^2)a\) if \(b\le\rho^2a\), and \(a+b-2\rho\sqrt{ab}\) otherwise. Indeed, at fixed \(A\) the minimizer of the second coordinate is \(\max(b,\rho^2 A)\), and the resulting function is increasing for \(A\ge a\ge b\). Interchange arguments when \(b>a\). The function is nondecreasing in each argument and homogeneous of degree one. If one child is known to have empty support its energy is exactly zero, and one copies the other bound without any loss.

Let \(F_V(j)\) lower-bound the energy of every attainable vector on \(V\) having exactly \(j\) nonzero leaves. The positive single-leaf entry is \(m_i\), with \(+\infty\) for impossible counts. For a cut and a total \(j\), minimize the combination above over all \(j_0+j_1=j\), using \(a=F_{V_0}(j_0)\) and \(b=F_{V_1}(j_1)\) in the two-occupied case. Disregard impossible splits. **Maximize these lower bounds over all cuts of \(V\)**. Every split gives a valid bound on the same original packet, since its two projections are points of the corresponding projected lattices and their cross term is bounded from below. Induction proves every table entry. This supplies the exclusions from any particular admissible decomposition automatically. Maxima over cuts and minima over support allocations also permit bounds from different decompositions to be used at different counts.

There are at most \(2^{l^2+O(l)}\) affine cells, by enumerating an origin and a linearly independent basis with at most \(l\) vectors. Gaussian elimination gives canonical cell names. Each cell has at most \(2^l\) hyperplane cuts, and at most \(M+1\) support counts. All Gram operations are on submatrices of the one original chart. Thus forming the table costs \(2^{O(l^2)}\) times a polynomial in the written input and chosen precision, plus the leaf computations. For a fixed order with only interval cuts, the same maximization has only \(O(M^3)\) cuts across all cells.

Repeated exact radicals are unnecessary. Round positive lower bounds down to a relative grid with multiplicative loss at most \(1+\xi\) per level, for any dyadic \(0<\xi<1\). Every cut halves the cell, so monotonicity and homogeneity bound the loss in the final table by \((1+\xi)^l\) relative to the recurrence with the same certified \(\rho\)'s and exact arithmetic. One square-root comparison by rational squaring suffices to compare a two-child expression with a proposed grid point. Exponent and mantissa can be found by bisection. A positive lower bound is at least the smaller leaf minimum times the product of \(l\) factors \(1-\rho_{\max}\) before grid rounding, and a feasible entry is at most the sum of the finite leaf minima by the upper choice \(A=a,B=b\). Thus bit work is polynomial in the input and \(\log(1/\xi)\). On an interval tree of depth up to \(M\), use that depth in the loss and bit estimates.

## Exact search and the original word

For a chosen \(k\), enumerate supports of at most \(k\) leaves. For each compute the **intersection** of the original lattice with that rational coordinate subspace by integer kernels. Skip rank zero. Solve exact ordinary SVP in the resulting rank at most \(bk\), using the original Gram. To list all its shortest words, after finding the squared minimum run CVP in every class modulo three times this intersection. Two distinct points in the first closed ball have distance at most twice its first length, less than the separation in a class. Keep the classes attaining the first grade and deduplicate. The total cost, including the support list, is \(\exp(O(k[b+\log(2M)]))\) times a fixed polynomial in the input size. [Exact ordinary SVP and CVP](https://cseweb.ucsd.edu/~pvoulgar/files/voronoi_full.pdf)

Let \(U\) be the least positive energy found. If every root entry for \(j>k\) is at least \(U\), a returned word is an original shortest word. If every such bound exceeds \(U\), the deduplicated list at \(U\) is the full original first shell. No minimum or suitable incumbent is needed as input. The test is silent if every enumerated intersection is zero or if its comparison fails. When \(M=O_r(n)\) and \(k(b+\log(2M))=O_r(\log^2(2n))\), both the table and the entire support search meet the target.

The [summed packet energy test](CAP_LOCAL_PACKET_ENERGY_DOWN_THE_FIELD_TOWER.md) gives a sufficient condition for this type of support conclusion in its regime. For a prescribed tree the exact lower recurrence relaxes integer leaf energies to reals above their certified floors and imposes the two-child energy inequalities. Each interval of energies above a finite positive entry is realizable in this relaxation: choose minimizing child energies recursively, then scale all energies together. The powered-energy induction therefore applies to the relaxed assignments as well when its strict cap hypotheses hold. Near-unit coupling is also allowed by the support table; it requires a useful lower bound from the complete decomposition.

## A coupled example with carries in the bit indices

On the written coefficient chart of \(R^2\) consider a form within a factor \(1\pm\theta\) of

\[
  q_e(x,y)=(1-e)\|y-\zeta^t x\|_0^2
                         +e(\|x\|_0^2+\|y\|_0^2),
       \qquad 0<e\le1/8,\quad \theta=1/100 .
\]

Assume \(0<e\) is rational. The algorithm receives the actual positive marked Gram and the written chart. The shift \(t\), scale \(e\), and relative reference comparison need not be supplied. The claim here concerns this chart; a change of ordinary basis with its chart map attached gives the same result. Binary \(e\) can be arbitrarily small. Couplings inside paired coordinates approach one as \(e\) tends to zero for the unperturbed form.

Normalize the exponent indices modulo \(n\). Pair \(x_i\) with \(y_{i+t}\), with the true sign at the negacyclic wrap. A union of complete pairs indexed by \(i\equiv a\bmod 2^j\) is an affine cell in the \(l=1+\log_2 n\) index bits comprising the track bit and the exponent bits. Indeed, conditional on the track bit, the low \(j\) exponent bits are the fixed bit strings for \(a\) or \(a+t\bmod 2^j\). Each bit is an affine function of the single track bit. Splitting each such cell on the next low bit, adjusted by the track bit, gives two affine children. This constructs an admissible complete-pair hierarchy for every shift \(t\), including carries. The table tries all these cuts implicitly.

All scalar leaf minima are at least \(1-\theta\). In a complete pair the two diagonal coefficients are at most \(1+\theta\), and its smallest eigenvalue is at least \(e(1-\theta)\). Hence its true coupling is at most \(1-e(1-\theta)/(1+\theta)\). Between unions of different complete pairs the reference form has zero cross term, so the actual coupling is at most \(\theta/(1-\theta)\). Choose the tested couplings sufficiently accurately, for example with additive overestimate at most \(1/100\) times a true uniform lower bound for \(1-\rho_{\rm true}\) obtained from the whole Gram. This costs polynomial bit time even at binary-small \(e\). A two-occupied pair has relaxed energy at least

\[
       m_* =1.98\,e(1-\theta)^2/(1+\theta).
\]

This uses \(H_\rho(a,b)\ge H_\rho(1-\theta,1-\theta)=2(1-\rho)(1-\theta)\). A singleton pair also costs at least \(m_*\). Across unions of pairs the tested coupling is below \(1/40\) (the added error is at most \(1/100\)). Consequently any support meeting at least two distinct pairs costs at least \(2(1-1/40)m_*\) in this hierarchy: a binary fork with both sides occupied incurs that bound, a one-child node copies it, and any higher two-child fork incurs the same bound anew. Each nonempty union has lower bound at least \(m_*\) by the same induction. This excludes in particular every support of size greater than two.

A signed copy of one matched pair is an original point of cost at most \(2e(1+\theta)\), strictly below the preceding exclusion even after a total downward grid loss of \(1.01\). The search with \(k=2\) thus certifies the full first shell, including all ties, without guessing \(e\) or \(t\). This example illustrates the input test at arbitrarily strong coupling. The reference form also has a direct pair decomposition. Its existence does not show the support test succeeds for all marked inputs.
