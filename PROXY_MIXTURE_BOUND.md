# What globally averaged proxy balls cost on dense lattices

Let \(L\) be a lattice of ordinary dimension \(D\) with physical metric \(G\). Write \(g=\operatorname{covol}_G(L)^{2/D}\) and \(\mu=\min_{0\ne x\in L}G(x)\). A positive proxy \(Q\) is additive across the coordinate groups of a binary tree, where each vertex has at most \(b\) independent physical coordinates. The coordinate spans form a rational direct sum. For each edge separating coordinate sets \(A,A^c\), suppose the **global** gluing group
\[
      L/\big((L\cap V_A)+(L\cap V_{A^c})\big)
\]
has cardinality at most \(W\). These are the genuine homogeneous groups before any energy or minimum-specific pruning. Write \(\nu(Q)=\min_{0\ne x\in L}Q(x)\) and \(t_Q=D^{-1}\operatorname{tr}(G^{-1}Q)\).

For every such frame, however it was acquired,
\[
                  \nu(Q)\ \le\ 3e\, s\,g\,t_Q,\qquad
                  s=\max\{1,b,\lceil2\log W\rceil\}.
\]
If \(\mu\ge\alpha Dg\) for a fixed \(\alpha>0\), the actual ball \(Q(x)\le\mu t_Q\) contains \(\exp(\Omega_\alpha(D/s))\) distinct integral words of \(L\) as \(D/s\) grows. In particular, both conclusions apply to arbitrarily many different frames in the [globally averaged window construction](PROXY_SHELL_WINDOWS.md).

## Chopping the tree and multiplying indices

Give each vertex weight equal to its coordinate dimension, including weight zero for vertices carrying only joins. Work upwards in the rooted tree. A child passes one connected remaining piece of weight less than \(s\), or passes nothing if its piece was detached. Combine the remaining children and their parent vertex. Whenever the result weighs at least \(s\), detach that piece by cutting the edge to its parent. Deal with the root as a final piece, without cutting an extra edge. Every detached piece weighs between \(s\) and \(2(s-1)+b\le3s\), and there are at most \(D/s\) cut edges. The final piece may have smaller or zero weight. Ignore zero-dimensional pieces in the volume product. For \(D\ge s\) the resulting number \(k\) of positive pieces is at most \(1+D/s\le 2D/s\).

Let \(d_j\) be the ranks of the pieces and \(A_j=L\cap V_j\) their pure lattices. One may execute the cuts in any order. Within a current piece of coordinate set \(C\), the kernel of the natural map \(L\cap V_C\) to the original global edge quotient is
\[
 (L\cap V_{C\cap A})+(L\cap V_{C\cap A^c}).
\]
Indeed the two coordinate projections of any sum supported in \(C\) are supported there separately. Thus every new index is at most \(W\). Multiplying conditional indices gives
\[
                 \Gamma=[L:\bigoplus_j A_j]\le W^{D/s}.
\]
The statement also applies if this total index bound can be verified directly. A width measured only inside successive pure sublattices on a different, unbalanced cutting order requires an independent bound on the newly used edges.

## The scalar certificate for the mixture

Set \(h_j=\min_{0\ne x\in A_j}Q(x)\). The elementary Hermite bound in rank \(d_j\) gives \(h_j\le d_j\operatorname{covol}_Q(A_j)^{2/d_j}\). It follows, for example, from Minkowski applied to a coordinate cube in a \(Q\)-orthonormal basis. The \(V_j\) are \(Q\)-orthogonal even if highly nonorthogonal in the original metric. Their covolumes multiply, giving
\[
 \begin{split}
  \nu(Q)&\le\prod_j h_j^{d_j/D}\\
        &\le 3s\,\Gamma^{2/D}\operatorname{covol}_Q(L)^{2/D}
         \le 3e s\, g\,\det(G^{-1}Q)^{1/D}
         \le 3e s\,g\,t_Q .
 \end{split}
\]
Both the determinant and trace comparisons use the original \(D\)-dimensional space. In particular the result allows very ill-conditioned frames.

Let \(\overline Q_i\) denote an average of conjugates by \(G\)-isometries, and assume \(\sum_i\overline Q_i\preceq G\). Then \(\sum_i t_{Q_i}\le1\). Taking common upper bounds on \(b,W\) gives
\[
                  v=\sum_i\nu(Q_i)\le3e s\,g .
\]
Thus \(3esg\,G^{-1}/D\) is an explicit separating trace functional applicable simultaneously to all these possible columns, including frames selected after previous failures. For the native degree-\(n\) split prime in coefficient metric, \(g=p^{2/n}\). On the dense family \(2^{n/4}\le p<2^{1+n/4}\) with \(\mu>n/64\), the ratio \(\mu/g\) is linear in \(n\). Hence the normalized-radius cost bound cannot be made quasipolynomial by optimizing this mixture with polylogarithmic \(b,\log W\). This conclusion applies to arbitrary rational coordinate frames and places no requirement of near-isometry. [Dense native family](PROFILE_REALIZABILITY.md)

## An explicit-list lower bound at the resulting radius

Fix one \(Q\), write \(H_0=3esg\,t_Q\), \(a_j=h_j/H_0\), and \(w_j=d_j/D\). The same product proof gives \(\sum_j w_j\log a_j\le0\), \(w_j\le3s/D\). Choose one genuine pure vector \(x_j\in A_j\) of cost \(h_j\) in each piece. They are independent, and \(Q\big(\sum_j m_j x_j\big)=\sum_j m_j^2 h_j\) for integer coefficients. The vectors can themselves be found by exact low-dimensional SVP in rank at most \(3s\).

Put \(R=\mu t_Q\), so \(R/H_0\ge\alpha D/(3es)\). Fix constants \(0<\ell\le\min\{1,\alpha/(6e)\}\) and \(T=e^2/\ell\). Giving each piece budget \(\ell H_0\) respects \(R\). If at least half the dimensional weight has \(a_j\le T\), there are at least \(D/(6s)\) such pieces. Choose any fixed number of these up to both \(D/(6s)\) and \(\alpha D/(3eTs)\), rounding down. All signed sums of the chosen vectors are affordable; there are \(\exp(\Omega_\alpha(D/s))\).

In the other case the weight of \(a_j>T\) exceeds one half. Writing \(z_+=\max(z,0)\) gives
\[
 \sum_j w_j(\log(\ell/a_j))_+
 \ \ge\ \log\ell+\tfrac12\log(T/\ell)=1.
\]
This follows by expanding \(z_+=z+(-z)_+\) and using the weighted geometric-mean bound. Take all multiples with \(|m_j|\le\sqrt{\ell/a_j}\) independently in every piece. Their log population is at least \(\tfrac12\sum_j(\log(\ell/a_j))_+\ge D/(6s)\). These words are in the **original** lattice; the count survives all of its gluing checks.

For a nonempty finite mix there is an \(i\) with \(\nu(Q_i)/v\ge t_{Q_i}\), since the left sides sum to one. Its enumerated radius \((\mu/v)\nu(Q_i)\) includes the ball just shown to be large. Moreover, under the arm distribution \(\Pr(i)=\nu(Q_i)/v\), the arms with \(\nu(Q_i)/v<\theta t_{Q_i}\) have total mass at most \(\theta\), for \(0<\theta<1\). Every remaining arm has the same exponential list bound with \(\alpha\) replaced by \(\theta\alpha\). An implicit method for measuring a physical subset of that ball may avoid enumerating it. [Filtered feature bases and actual grade witnesses](WEIGHTED_FEATURE_WINDOWS.md) The bound identifies the cost of explicit listing even when the number of occupied interface states and their price are favorable. It does not address local filters that remove assignments using the true energy or stationarity before enumerating the ball.

## A preserving cut from an attained residual

For a finite applied family of positive rational proxies averaged over the full scalar rotation group, set \(H=G-\sum_i\overline Q_i\succeq0\). Every nonzero word of physical energy at most an attained incumbent \(U\) satisfies \(H(x)\le U-v\). This can produce a strict reduction for **all** relevant energies. A matrix-dual optimum satisfying complementary slackness \(\operatorname{tr}(HX)=0\), \(X\succeq0\), exposes \(\operatorname{im}X\subseteq\ker H\). Containment of actual affordable words is tested integrally.

Compute the rational kernel of \(H\) and form the image lattice of \(L\) in the quotient, with positive metric induced by \(H\) and the inherited scalar action. Take its canonical filtration prefix of normalized slopes at most \(\sqrt{U-v}\). Orthogonal projection onto the remaining quotient contracts lengths and its least normalized determinant exceeds that cutoff. Every word with \(G(x)\le U\) projects to zero there. If the prefix is proper, its inverse image supplies an original lower-field-rank cut without class guesses. The test applies to any feasible mix and requires a priced filtration call on the residual module. In ring rank one a full-rank scalar-invariant metric is semistable; a proper homogeneous prefix in that quotient would exclude every nonzero word and cannot contain the incumbent. At larger rank the prefix need not be trivial. [Canonical filtration and decoding scope](PUBLISHED_BOUNDARY.md)
