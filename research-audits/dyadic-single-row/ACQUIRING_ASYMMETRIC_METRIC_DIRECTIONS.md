# Choosing directions for an obtuse-superbase majorant

Alexander Kolpakov

Let \(L\) have ordinary dimension \(D\), positive quadratic form \(q\), and squared minimum \(\mu\). A search can use an overgroup \(E\supseteq L\) of index \(M\) and a majorant \(Q\ge q\) with an obtuse superbase on \(E\). Covering one shortest word \(w\) at \(Q(w)\le\gamma\mu\) gives the enumeration bound \((2+DM)^{O(\gamma)}\operatorname{poly}(S)\), where \(S\) includes written bit lengths. Which directions can the search keep inexpensive? A determinant test applies to every rational subspace, including those chosen using the full input. A probability bound below applies when one samples the axes and then fits their weights to the input. [Enumeration, equations (3), (5) and (6)](../../MIDPOINT_FACET_SEARCH.md)

## A determinant bound on every section

For a rank-\(r\) lattice \(K\) write \(g_Q(K)=\operatorname{covol}_Q(K)^{2/r}\), using the volume induced on its real span. Put \(m=\min_{0\ne x\in L} Q(x)\). For an absolute \(C\), every nonzero sublattice \(K\subseteq L\) satisfies
\[
                       m\le C\,g_Q(K)\log(2+DM).                       \tag{1}
\]
The case \(K=L\) was obtained in the single-orbit analysis. The volume estimate can use the dimension of any section, while the growth estimate still uses the ambient superbase. [Full-dimensional bound](SUBEXPONENTIAL_SHORTEST_PROFILE_REALIZATION.md#what-an-obtuse-superbase-search-pays-on-a-single-shortest-orbit)

In the \(Q\)-metric on the span of \(K\), a cube of side \(2\sqrt{g_Q(K)}\) has volume \(2^r\operatorname{covol}_Q(K)\). Some translate contains at least \(2^r\) points of \(K\), by averaging over its fundamental cell. Subtract one point. All the resulting differences have squared energy at most \(4r g_Q(K)\). Write \(N_E(t)\) for the number of ambient points of squared energy at most \(t\), including zero. Then \(N_E(4r g_Q(K))\ge2^r\), and one of these points is nonzero in \(L\). In particular \(4r g_Q(K)\ge m\), even for \(r=1\).

At \(t=m/2\), two distinct points in the same class of \(E/L\) have nonpositive inner product since the squared length of their difference is at least \(m\). There are at most \(2D\) such nonzero points in a class, and the zero class contains just zero. Thus \(N_E(m/2)\le2DM\). Apply the superbase ball bound \(N_E(at)\le[(D+2)N_E(t)]^{O(a)}\) at \(t=m/2\) with \(a=8r g_Q(K)/m\). Taking logarithms cancels \(r\) and proves (1).

## Adaptive integral directions and LLL flags

Let \(y_1,\ldots,y_k\in L^\#\) be independent integral linear forms, \(k<D\). Put \(W=\bigcap_i\ker y_i\), \(K=L\cap W\), and suppose \(Q|_W\le\gamma_0 q|_W\). Define \(g=g_q(L)\) and let \(\|y\|_{q^\#}\) be the dual length. Then
\[
  \left(\frac{\mu/g}{C\gamma_0\log(2+DM)}\right)^{(D-k)/2}
       \le g^{k/2}\operatorname{covol}_{q^\#}(Y)
       \le \prod_{i=1}^k \sqrt g\,\|y_i\|_{q^\#},
       \qquad Y=L^\#\cap\operatorname{span}_{\mathbb R}\{y_i\}.        \tag{2}
\]
Indeed \(K\) is primitive. Extend a basis of \(K\) to a basis of \(L\) and project the remaining columns orthogonally onto \(W^\perp\). The projected lattice has dual \(Y\), so \(\operatorname{covol}_q(K)=\operatorname{covol}_q(L)\operatorname{covol}_{q^\#}(Y)\). Saturation and Hadamard give the upper bound in (2). The lower bound follows from \(g_Q(K)\le\gamma_0 g_q(K)\) and \(\mu\le m\) in (1).

The integer kernel and its squared Gram determinant are computable by rational linear algebra and Hermite normal form in polynomial bit time. The restricted majorization inequality is an exact matrix test for supplied rational forms. Equation (2) permits the normals, complement metric, all mixed entries, and the overgroup to depend on \(G,J\). On polynomial-length canonical unitary unary inputs one can have \(g=1\) and \(\mu\ge cD\). With \(\sqrt g\,\|y_i\|_{q^\#}\le D^A\) for fixed \(A\) and \(k=\operatorname{polylog}D\), the surviving section satisfies \(g_q(K)/g\le D^{2Ak/(D-k)}=1+o(1)\). Thus \(\gamma_0\log(2+DM)=\Omega(D)\) even if the section contains a shortest word. Taking arbitrarily large data-dependent linear combinations of these probes still leaves their common kernel inexpensive. The hypothesis bounds the numerical lengths of the underlying probes. A polynomial bound on their bit lengths permits much larger primitive normal determinants. [Canonical unimodular high-minimum inputs](../../IDEAL_CLASS_MINIMUM.md)

In any size-reduced \(\delta\)-LLL basis of \(L\) in \(q\), take \(W\) to be the span of the first \(D-k\) columns. For \(a=\sqrt{\delta-1/4}\), successive Gram–Schmidt lengths obey \(s_{j+1}\ge a s_j\). Average \(\log s_i-\log s_j\le(j-i)\log(1/a)\) across \(i\le D-k<j\). The average of \(j-i\) is \(D/2\), giving \(g_q(L\cap W)\le g\,a^{-k}\). A majorant bounded by \(\gamma_0 q\) on that prefix therefore requires \(\mu/g\le C\gamma_0 a^{-k}\log(2+DM)\). This holds for every such reduced basis, including one computed afresh from the input.

## Haar axes with fitted weights

Fix an input with \(\mu/g\ge cD\). Draw a \(q\)-orthonormal basis uniformly. Within that basis allow all positive diagonal forms \(Q\), with eigenvalues, overgroup and superbase chosen after sampling. For any fixed \(A>0\), the probability that some such chart has \(Q\ge q\) and covers any shortest word at
\[
                     \gamma\log(2+DM)\le(\log D)^A                     \tag{3}
\]
is at most \(\exp[-(s-o(1))D\log D]\) for each fixed \(0<s<1/2\).

For a fixed shortest \(w\), let \(u_j\) be the coordinates of \(w/\sqrt{\mu}\) in the random basis and \(\lambda_j\) the eigenvalues of \(Q\) relative to \(q\). Write \(\lambda=(\prod_j\lambda_j)^{1/D}=g_Q(L)/g\). Apply (1) to \(L\) and use \(m\ge\mu\), obtaining \(\lambda\ge cD/[C\log(2+DM)]\). Arithmetic and geometric means give a necessary condition simultaneously for every choice of weights,
\[
    \sum_j\lambda_j u_j^2\le\gamma
       \quad\Longrightarrow\quad
    \prod_j(Du_j^2)\le(\gamma/\lambda)^D
              \le \left[\frac{C(\log D)^A}{cD}\right]^D.                \tag{4}
\]
The squares follow the Dirichlet distribution with parameters \(1/2\), as seen by normalizing independent standard Gaussians. Integrating their density gives
\[
 \mathbb E\prod_j(Du_j^2)^{-s}
 =D^{-Ds}\frac{\Gamma(D/2)}{\Gamma(D(1/2-s))}
        \left[\frac{\Gamma(1/2-s)}{\Gamma(1/2)}\right]^D
 \le C_s^D,
\]
where the final inequality follows from Stirling's formula. Markov's inequality in (4) gives the stated exponent for one word. Disjoint open balls of radius \(\sqrt\mu/2\) centered at the shortest words lie in the ball of radius \(3\sqrt\mu/2\), bounding their number by \(3^D\). A union bound covers all shortest words and also any \(\exp(o(D\log D))\) sampled flags with these Haar marginals.

The same bound holds for discretized flags coupled to the ideal sample with every normalized axis within \(D^{-D}\) in physical distance. A fixed sphere coordinate has probability \(O(\sqrt D\,D^{-D})\) of absolute value at most \(2D^{-D}\). Sum this bound over all coordinates of all shortest words. Outside that event each absolute coordinate in the rounded frame is at least half its original value. Thus (4) for the rounded frame allows at most an extra \(4^D\) on its right for the ideal frame. Rational directions with this accuracy can be obtained by approximating the ideal axes within \(D^{-D}/(100D)\) and applying rational \(q\)-Gram–Schmidt, retaining the unnormalized direction vectors. Every prefix of the approximating matrix in physical orthonormal coordinates differs from an isometry by at most \(\sqrt D\) times the column error in operator norm. Its orthogonal projector moves by at most twice that operator error, which also bounds the error of each new direction up to an absolute constant after normalization. The necessary written precision is polynomial in the Gram bit length and \(D\log D\).

Equation (1) tests any proposed inexpensive rational section. Equation (4) additionally bounds the success probability for sampled axes, including weights chosen adaptively within those axes. A selector choosing unrestricted eigendirections from the full Gram can have a different distribution. Finding a majorant with one affordable shortest word by that method remains open.
