# Shortest words in a tower of scalar factors near the ramified endpoint

At every level of a dyadic tower allow a different odd tap and a scalar factor \(A+B(\xi^j+\xi^{-j})\), with \(A\ge2|B|>0\). All the endpoint factors can be removed at once by a change of coordinates on the actual lattice. The image has one ramified congruence on its bottom packets. The residual metric can couple every packet. The support tests below use that metric on every final section. For aligned factors, a single weighted bottom lattice suffices on arbitrarily tall families with \(A=2|B|+1\). The bottom dimension can be large when its resulting metric admits an exact solver.

## The acquired chart

Write \(K=\mathbb Q(X)\), \(X=\zeta_{2n}\), \(E=\mathbb Q(\eta)\), \(\eta=X^N\), \(b=[E:\mathbb Q]\ge2\), \(N=n/b=2^L\ge2\). Let \(P\) be an \(O_E\)-projective Hermitian lattice of ring rank \(r\), with ordinary positive rational quadratic form \(Q\) given by its normalized trace. On \(P_K=O_K\otimes_{O_E}P\) let \(Q_*\) be the extension with normalized trace. Its relative power basis gives \(Q_*(\sum_{j<N}X^j z_j)=\sum_j Q(z_j)\). For a totally positive real field element \(u\), write \(Q_{*,u}\) for the trace form obtained by multiplying the field-valued form by \(u\).

Index the tower levels from the top by \(0\le i<L\), with \(\xi_i=X^{2^i}\) of field degree \(m_i=n/2^i\). At an active level set \(p_i=|B_i|>0\), \(D_i=A_i-2p_i\ge0\), \(u_i=1+\operatorname{sgn}(B_i)\xi_i^{j_i}\), \(j_i\) odd. The physical form on \(P_K\) is \(Q_{*,W}\), where \(W=\prod_i(D_i+p_i u_i\bar u_i)\) over the active levels. Scalar moves contribute an overall positive rational scale. Put \(\pi=1-X,\ \lambda=1-\eta\). For every subset \(S\) of active levels,
\[
 f_S=\prod_{i\in S}u_i,\qquad
 (f_S)=\pi^{k_S}O_K,\qquad k_S=\sum_{i\in S}2^i<N.
\]
Indeed \(1\pm\xi_i^{j_i}\) generates the dyadic prime at level \(i\), and its extension has valuation \(2^i\). In particular \(\lambda P_K\subseteq f_SP_K\subseteq P_K\), since \((\lambda)=\pi^N O_K\). This argument uses scalar ideals and so applies to nonfree \(P\).

For hidden factors on a bare marked Gram, use the intrinsic pairing-ideal trials and the grouping of the corrected ordinary orthogonal summands to acquire and verify the whole extension chart. For strict \(A_i>2p_i\) at degree \(m_i\ge16\) use the planar recovery there. At equality, after \(\gcd(A_i,B_i)=1\) normalization, the additional trials are just \((A_i,B_i)=(2,\pm1)\) for every odd \(j_i\). Test their principal ideals against the same two candidates. At the endpoint \(w=u_i\bar u_i\) has valuation two in its own field and no odd divisor. The earlier height reset after successful ideal equality therefore still applies. These trials add only \(O(m_i)\) choices at that degree. Positive definiteness holds at equality since a primitive root of order \(2m_i>2\) never maps to either \(1\) or \(-1\). Lower degrees below 16 can enter the base calculation; for the published blind bound it suffices that all searched moves have degree at least 16. Once the factors have been divided out, verify the integral packet decomposition and restoration of the original Gram, just as on the strict branch. The number of paths, including false trials, is \(2^{O(\log^2(2n))}\) and their heights have a polynomial original-bit bound. Only the ordinary orthogonal decomposition in this acquisition uses a bounded-error quantum subroutine. The calculations below are classical on a verified chart. [Hidden factors and original-coordinate packet acquisition](HIDDEN_SCALAR_MOVES_AND_MIXED_SHORTEST_WORDS_IN_TENSOR_SECTIONS.md)

## Two ways to certify a support budget

For the full set of active levels put \(f=\prod_i u_i\) and \(\delta_i=D_i/p_i\). In coordinates \(y=fx\), divide all physical grades by \(\prod_i p_i\). The physical form is \(Q_{*,h}\) on \(fP_K\), where
\[
 h=\prod_i\left(1+\frac{\delta_i}{u_i\bar u_i}\right)\ge1,\qquad
 h_E=\operatorname{Tr}_{K/E}(h)/N .
\]
All field inequalities here are at all real embeddings. On one packet the restricted form is exactly \(Q_{h_E}\), using the analogous lower-field notation. If \(h\ge l h_E\) for a rational \(l>0\), a word with \(t\) occupied packets costs at least \(tl\mu(P,Q_{h_E})\). The legal pure word \(y=(1+i)z\) for a lower first \(z\) of that metric costs exactly \(2\mu(P,Q_{h_E})\), since \(i\in E\) and \(1+i\in\lambda O_E\). Consequently every first has \(t\le2/l\). For an integer support allowance \(s\), it suffices that \((s+1)h-h_E\,2\) be totally positive. This is an exact test on the written field elements. The same argument works in any of the subset charts using \(W/(f_S\bar f_S)\) as the physical weight. The one-sided trace bound and the single-packet ramified comparison have prior unary and coefficient-lattice versions. Here all the charts arise together from the hidden scalar tower. [Unary one-sided trace test](PURE_PACKET_MINIMA_FROM_THE_PROFILE_OF_A_CUBIC_HYPERPLANE.md) · [Ramified block comparison](../../RAMIFIED_BLOCK_TRANSFER.md)

An independent certificate uses every subset simultaneously. Compute the lower minimum \(\mu=\mu(P,Q)\) when its solver is paid. There is a positive expansion on the **same** original word
\[
 Q_{*,W}(x)=\sum_S c_S Q_*(f_Sx),\qquad
 c_S=\prod_{i\in S}p_i\prod_{i\notin S}D_i,\qquad \sum_S c_S=\prod_i(D_i+p_i).
\]
Zero coefficients can be omitted. For each positive term search supports of size at most \(s\) in \(f_Sx\); there are at most \(2^L=N\) charts. A nonzero word missed in every such chart costs at least \((s+1)\mu\sum_S c_S\). If the best computed original cost \(U\) is strictly below this quantity, the union contains every original first. Equality suffices to return one first. The test uses a single numerical comparison after all the prescribed original sections have been solved.

For a given chart and support \(T\), intersect \(f_SP_K\) with \(\sum_{j\in T} X^j(E\otimes P)\) by rational linear algebra and integer normal forms; here \(E\otimes P\) denotes \(E\otimes_{O_E}P\). On the inverse image under \(f_S\) use the inherited original Gram. Nonzero sections have ordinary rank at most \(rb|T|\). A single-exponential exact SVP call solves each, and CVP in the residue classes modulo three times that section lists every tied first when needed. Distinct firsts in one such residue class would have nonzero difference of length at least three times the first length. Remove duplicate words after mapping back. For a configured \(s_0\), loop \(1\le s\le s_0\) and stop upon a successful certificate. All trials, including failures, cost at most \(2^{O(\log^2(2n))}(2N)^{O(s_0)}2^{O(rb s_0)}\operatorname{poly}(\beta,n)\) on the hidden-chart branch, with a fixed exponent on the original bit length \(\beta\). The explicit chart transformations have polynomial bit height by ordinary field multiplication, inversion and normal forms. Thus \(s_0=O(\log(2n))\) and \(rb s_0=O(\log^2(2n))\) give strict quasipolynomial cost. The support allowance is fixed before trying any unsuccessful charts.

At exact endpoints \(h=1\). For \(k_S>0\) the pure packets in \(f_SP_K\) are precisely \(X^j\lambda P\). Indeed modulo \(\lambda P_K\) its image is the ideal \((1+X)^{k_S}\) in \((P/\lambda P)\otimes_{\mathbb F_2}\mathbb F_2[X]/((1+X)^N)\), which contains no vector-supported monomial with nonzero coefficient. Every mixed word costs at least \(2\mu(P,Q)\), whereas a first of \(\lambda P\) costs at most that much by \(1+i\). Thus one exact \(\lambda P\) minimum suffices at nontrivial exact endpoints. The support test also lists the mixed ties. At \(k_S=0\) the ordinary orthogonal extension gives the single-packet answer directly.

## A strict aligned family with a closed lower-field metric

Take \(u_i=1+X^{2^i}\) at all \(L\) levels; an odd power reparametrization of the full relative basis works as well. Put \(N_i=2^{L-i}\). Now \(k=N-1\), \(f=(1-\eta)/(1-X)\), and the nonzero residue words in \(fP_K/\lambda P_K\) are precisely the repetitions of a common nonzero vector in \(P/\lambda P\): the polynomial \((1+X)^{N-1}\) has every coefficient one modulo two. The original word in the unrotated pure section is \(x=(1-X)w\), \(w\in P\). Its **exact** physical grade, divided by \(\prod_i p_i\), is
\[
 Q(\lambda w)+C Q(w),\qquad
 C=\sum_{t=0}^{L-1}2\delta_t\prod_{j>t}(2+\delta_j).
 \tag{1}
\]
To verify this, expand the product metric over subsets. The full subset gives the first term. If \(t\) is the least missing index, then
\[
 (1-X)\prod_{i\in S}(1+X^{2^i})
 =(1-X^{2^t})\prod_{i\in S,\ i>t}(1+X^{2^i}).
\]
Its \(2^{1+|\{i\in S:i>t\}|}\) signed monomials have distinct packet indices strictly less than \(N\), by their binary digits. Summing their squared energies with coefficients \(\prod_{i\notin S}\delta_i\) gives (1), including the case \(w=0\).

For a fixed \(c>0\), if \(\delta_i\le c/N_i\) then \(C\le c e^{c/2} L\), using \(\sum_i 1/N_i<1\). A lower first \(w\) gives a pure incumbent of cost at most \((4+C)\mu\). Since \(h\ge1\), every upper first in the \(y\)-chart has at most \(\lfloor4+C\rfloor\) occupied packets. This proves the configured support bound for a linear denominator scale \(p_i/D_i\ge N_i/c\). The lower first used to prove the bound need not be supplied to the original section searches.

There is a stronger conclusion when
\[
 N\ge4,\qquad C<\min_{\sigma:E\hookrightarrow\mathbb C}|\sigma(1-\eta)|^2
          =4\sin^2(\pi/(2b)).
 \tag{2}
\]
Write \(\mu_1=\mu(\lambda P,Q)\le2\mu\). Choose a minimizing \(\lambda w\) in this lattice. Inequality (2) gives \(C Q(w)<Q(\lambda w)\), so (1) yields a pure incumbent strictly below \(2\mu_1\). In the \(y\)-chart any mixed word of zero residue has at least two nonzero \(\lambda P\) packets and costs at least \(2\mu_1\). A nonzero residue word has \(N\) occupied packets and costs at least \(N\mu\ge2\mu_1\). These bounds hold in the residual metric because \(h\ge1\). Thus **every first is pure in \(y\)** and all firsts are precisely
\[
 X^j(1-X)w,\quad 0\le j<N,\qquad
 w\in\operatorname{Min}\bigl(P,Q_{\,w_C}\bigr),\qquad
 w_C=2+C-\eta-\bar\eta .
\]
One inherited lower SVP therefore suffices even for a large base dimension; listing all upper ties requires the corresponding lower shell. The condition depends only on the recovered factors. The elementary lower bound \(\min|\sigma(1-\eta)|^2\ge4/b^2\) often certifies it with rational arithmetic.

For instance take \(D_i=1,\ p_i=Lb^2N_i,\ A_i=2p_i+1\). Then \(C\le b^{-2}\exp(1/(2Lb^2))<4/b^2\). Every move with degree at least 16 is recovered by the strict planar trial. At each move the earlier sufficient first-shell test \((A_i-3p_i)\mu_i+2D_i d_i>0\) fails, since its grade divisor \(d_i\le\mu_i\) and \(p_i>3\). Formula (2) solves the entire run without certifying any next distinct grade.

To obtain an explicit growing normalized minimum, start from a lower lattice \(P'\) with a source-only solver and place its Hermitian metric divided by \(w_C\) on the same module \(P\). The recovered one-packet task is then exactly the original metric of \(P'\). Its normalized squared minimum is preserved up to an absolute constant in the displayed family. In fact let \({\rm GM}_m\) denote the geometric mean over all embeddings at degree \(m\). For dyadic \(m\ge2\), \(v=2+\delta\pm(\xi+\bar\xi)\), and \(r_++r_+^{-1}=2+\delta\) with \(r_+\ge1\), the cyclotomic norm gives
\[
  1\le{\rm GM}_m(v)=r_+(1+r_+^{-m})^{2/m}
      \le e^{\sqrt{\delta}}2^{2/m}.
\]
The last step uses \(2\cosh(\log r_+)\ge2+(\log r_+)^2\). Orthogonal extension preserves the bottom squared determinant scale, and a real scalar weight multiplies that scale by its field geometric mean at every ring rank. The ratio of the normalized upper minimum to the normalized minimum of \(P'\) is therefore \({\rm GM}_b(w_C)/\prod_i {\rm GM}_{m_i}(2+\delta_i+\xi_i+\bar\xi_i)\). Its numerator and denominator are each bounded above by an absolute constant, since \(\sum_i\sqrt{\delta_i}=O(1)\), \(\sum_i 1/m_i\le1/b\), and \(C\le4/b^2\). They are each at least one. Taking \(b\) of order \(\sqrt n\) and the recognized \(A=3,B=1\) growing tower for \(P'\) gives a polynomially growing normalized minimum, with a further order-\(\log n\) strict near-endpoint run above it. The bottom tower can be recognized anew in the inherited metric. All coefficients in this construction have polynomial bit height; multiplying the two quasipolynomial path budgets retains a fixed exponent on the original input height. For arbitrary strong unaligned runs, the support and joint tests above still require a passing certificate. [Recognized growing lower tower](HIDDEN_SCALAR_MOVES_AND_MIXED_SHORTEST_WORDS_IN_TENSOR_SECTIONS.md)
