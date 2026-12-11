# Selecting folded physical windows from exact local affine hulls

Identify a source field space with \(F\in E[T]_{<k}\) by a written invertible linear map. Take an affine lattice \(M\), original quadratic distance \(q\) and cap \(B\). At distinct rational starts \(t_i\), use readings \((F(t_i),\ldots,F(t_i+s-1))\), \(1\le s\le k\). Compute the attained affine image \(Y_i\) of these readings jointly with any linear guard rows. Let \(p\) bound their ordinary ranks. The positive local quadratic distances satisfy \(\sum_i q_i(y_i(x))\le q(x)\). [Physical frames](AFFINE_QUADRATURE_FRAMES_FROM_A_HERMITIAN_GRAM.md) · [Folded agreement in residue rings](../../CODED_AFFINE_TOWER_READINGS.md) · [Parity CVP](PARITY_CVP_FOR_AFFORDABLE_AFFINE_HULLS.md)

The algorithm finds a passing catalogue of one affine field subspace per site or a skip whenever any passes the rank-and-miss-cost test below. It then returns a least admissible word through \(B\), or certifies absence there. Failure of the test is reported separately. The deterministic cost is \(2^{O(p+(s-1)[E:\mathbb Q])}\operatorname{poly}(\beta,N,k,s)\) for \(N\) sites, including computing the windows. It is independent of the numerical cap and local point counts.

## Acquiring local choices

Compute one nearest representative per parity class of \(Y_i\). For every radius simultaneously the affordable representatives generate the integer affine hull of the corresponding local ball by midpoint descent. Project onto the field symbols and take affine span over \(E\), sorting representatives by grade and processing ties together. Record each attained proper span \(U\), its dimension \(r\), and the next grade at which its span increases. That grade is the exact cheapest cost outside \(U\), taken as infinity when it never increases.

Deduct the cheapest grades \(m_i\) at all sites to give residual budget \(B'=B-\sum m_i\), with emptiness if this is negative. Write \(c_i\) for the miss surcharge over \(m_i\). For any affine flat of positive surcharge the recorded span of symbols strictly below its first exit lies inside it, has no larger dimension and no smaller surcharge. This includes the terminal span at infinite surcharge. A choice with zero miss surcharge can always be missed in the independent pattern test below, giving negative payoff. Skipping it dominates that worst case. These observations cover arbitrary affine windows, including an empty one.

## Optimizing ranks and miss costs

A hit contributes codimension \(a_i=s-\dim U_i\), a miss contributes \(a_i-(s+1)\), and a skipped site contributes zero with \(a_i=0,c_i=\infty\). Require total payoff strictly greater than \(s(k-1)\) for every pattern of misses whose total surcharge is at most \(B'\). This uses exact common lifts within every window and relaxes compatibility between windows.

Fix the total \(A=\sum a_i>s(k-1)\). The smallest number of misses that spoils success is \(b=\lceil(A-s(k-1))/(s+1)\rceil\). The catalogue passes precisely if the sum of its \(b\) cheapest miss costs exceeds \(B'\). Replace infinite costs by one sentinel greater than \(B'\) and every finite cost, preserving the pass decision. The sum of the \(b\) smallest numbers is
\[
        \max_{\lambda\ge0}\left[\sum_i\min(c_i,\lambda)-(N-b)\lambda\right].
\]
The maximum is attained at a breakpoint. For each \(A\le sN\) with \(b>0\), try zero and every pooled cost breakpoint as \(\lambda\). At fixed \(A,\lambda\), a dynamic program indexed by site and accumulated codimension maximizes \(\sum_i\min(c_i,\lambda)\) and records the choices. The two maxima commute, so this finds a passing choice if one exists. All failed choices are accounted for in polynomial time. Strict comparison at \(B'\) retains cap ties.

## Recovering physical words

Let \(m\) be the number of active sites and \(H=m-b+1\). Each affordable word hits at least \(H\) active windows. Then \((s+1)H-\sum_{\rm active}(1+\dim U_i)>s(k-1)\) and \(H>k-1\). Look for a nonzero \(A_0(T)+\sum_{j=0}^{s-1}B_j(T)Z_j\) vanishing on each active window at its start, with \(\deg A_0<H,\ \deg B_j<H-(k-1)\). The strict inequality counts more unknown coefficients than linear conditions. Substituting \(Z_j=F(T+j)\) gives a polynomial of degree below \(H\) vanishing at \(H\) distinct starts, hence an identity. If all \(B_j\) vanish this excludes every qualifying word.

Otherwise solve this identity as an affine system in the coefficients of \(F\). Its kernel dimension is at most \(s-1\) over \(E\). If \(s\) independent homogeneous solutions \(F_l\) existed, \(\det(F_l(T+j))\) would vanish identically. Choose an equivalent basis with distinct degrees, and replace the shifted columns by forward differences of orders \(0,\ldots,s-1\). The coefficient in degree \(\sum_l\deg F_l-\binom{s}{2}\) is a nonzero product of the leading coefficients and the Vandermonde in those degrees, using the falling factorials. This uses characteristic zero and also works for overlapping windows.

Pull back the resulting space, intersect with the actual original affine lattice by integer normal forms and solve CVP about the given center in rank at most \((s-1)[E:\mathbb Q]\), accounting for the perpendicular cost. To exclude physical zero, use one closest representative per parity class. In an affine intersection containing zero, a nonzero optimum \(v\) in the zero class whose chosen representative is zero would have a strictly closer nonzero midpoint \(v/2\). The other classes and cosets pose no zero issue. Test rank zero directly. Reprice in the original metric and check the cap. All linear systems have polynomial dimensions and bit heights in the written input and the numerical parameters stated above.

On a homogeneous unary \(K\)-ideal, the ball through the minimum contains zero and the \([K:E]\) independent rotations \(w,\zeta w,\ldots,\zeta^{[K:E]-1}w\). Thus for \(s-1<[K:E]\) a single lower-dimensional affine space cannot contain this entire ball. The test can succeed on restricted branches and on lattices whose affordable words span a smaller space. An algorithm using different branches to cover different orientations must also acquire those branches.
