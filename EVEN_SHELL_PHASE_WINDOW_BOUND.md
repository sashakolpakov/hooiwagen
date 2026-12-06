# A lower bound on foreign weight in a broad Fourier window at exact even energy

Consider the coefficient metric, an odd prime row \(\sigma\), and an exact even decision grade \(2\le k\le\min(\mu(\ker\sigma),n/12)\). Let \(H_1,\ldots,H_m\) be the [local-dilation responses](LOCAL_DILATIONS_HALF_BALL.md) on one physical chart. Each response is the characteristic function of a probability distribution on frequencies,

\[
   H_\ell(y)=\mathbb E_{a_\ell}e_p(a_\ell\sigma(y)).
\]

For each response there is a light piece of mass \(w_\ell>0\) with \(a_\ell=r_\ell+t_\ell(b_\ell+c_\ell z)\), \(|z|\le Z_\ell\). The light-word law within that piece is arbitrary. All frequencies and distributions are fixed for the theorem. Assume a common nonzero physical stride \(h\) and range \(X\ge1\). The piece has an integer \(q_\ell\le Q\) and an integer numerator such that \(t_\ell h c_\ell/p\) differs modulo one from that rational of denominator \(q_\ell\) by at most \(T/\max(1,X Z_\ell)\). A constant frequency also qualifies, with zero error. Write

\[
                g=\prod_{\ell=1}^m w_\ell^2,\qquad
                L=\operatorname{lcm}(q_1,\ldots,q_m)\le Q^m .
\]

The distributions outside the selected pieces may be arbitrary. A heaviest piece among \(J\) choices gives \(g\ge J^{-2m}\).

Suppose there is a vertex subset \(C\subseteq\{0,1\}^n\) of density \(\pi\) such that for every \(v,v'\in C\) at Hamming distance \(k\), their ordinary integral difference \(y=v-v'\) lies in the physical chart, with

\[
  \sigma(y)=h x\pmod p,\qquad x\in L\mathbb Z,\qquad
  |x|\le X/[32\pi_{\rm circ}m(1+T)] .
\]

Here \(\pi_{\rm circ}\) denotes the circle constant. Then the following bound holds for the *actual* total squared weight of the foreign signed ternary words of weight \(k\) in this chart, with no averaging over shifts, dilations or phases,

\[
 \sum_{\substack{y\in\text{chart},\ y_i\in\{-1,0,1\}\\
                  \|y\|^2=k,\ \sigma(y)\ne0}}
                 \left|\prod_{\ell=1}^m H_\ell(y)\right|^2
 \ \ge\ \binom nk\left[2^k\bigl(g\pi^2/2-\beta\pi\bigr)-2\right],
 \qquad \beta=(n+1)2^{-k/4}.
\]

### A Fourier estimate on exact-distance cube edges

Let \(T_k\) be the self-adjoint Markov operator that flips a uniform set of exactly \(k\) bits of an \(n\)-cube vertex. Its smallest eigenvalue is at least \(-\beta\). Indeed the Walsh characters of weight \(j\) have eigenvalue \(K_k(j)/\binom nk\), where \(K_i(j)=[z^i](1-z)^j(1+z)^{n-j}\). Summing over cube vertices or applying Walsh orthogonality twice gives \(\sum_j\binom nj K_k(j)^2=2^n\binom nk\). The use of these polynomials for distance graphs is standard in the Hamming association scheme. [Delsarte's method and Krawtchouk polynomials](https://www.ias.edu/sites/default/files/math/csdm/05-06/nalon_graph_powers_delsarte_hoffman_ramsey_and_shannon.pdf)

With \(s=n-2j\), logarithmic differentiation of the generating function gives \((i+1)K_{i+1}=sK_i-(n-i+1)K_{i-1}\). Thus \(k!K_k\) is the characteristic polynomial of the \(k\)-vertex tridiagonal matrix with zero diagonal and successive off-diagonal entries \(\sqrt{i(n-i+1)}\), \(1\le i<k\). All its roots have absolute value at most \(2\sqrt{kn}\) by the row-sum bound. The leading coefficient is positive and \(k\) is even. Hence a negative eigenvalue occurs only where \(|j/n-1/2|\le\sqrt{k/n}\).

For \(\rho=k/n\le1/12\) binary entropy \(H_2\) satisfies

\[
 1-H_2(1/2-\sqrt\rho)
 \le \frac{2\rho}{(1-4\rho)\ln2}
 \le \frac {3\rho}{\ln2},\qquad
 H_2(\rho)\ge \rho\log_2(1/\rho)+\rho(1-\rho)/\ln2.
\]

The first inequality follows by expanding the entropy deficit in its even Taylor series with coefficients \(1/((2i)(2i-1)\ln2)\) in \(2\sqrt\rho\). The two bounds imply \(H_2(\rho)+H_2(j/n)-1\ge \rho/2\) throughout the possible negative range, since \(\log_2(12)+(11/12-3)/\ln2>1/2\). Using \(\binom na\ge 2^{nH_2(a/n)}/(n+1)\) in the orthogonality bound proves the stated \(\beta\).

### Keeping the positive part of the tensor expansion

Draw uniform \(v\) and then a uniform distance-\(k\) neighbor \(v'\). For each field frequency \(d\), the expectation of \({\bf1}_C(v){\bf1}_C(v')e_p(d\sigma(v-v'))\) is a real quadratic form of \(T_k\) on \({\bf1}_C(v)e_p(d\sigma(v))\). The spectral estimate bounds it below by \(-\beta\pi\). At \(d=0\) the projection on constants gives the stronger lower bound \(\pi^2-\beta\pi\).

Expand the squared product by drawing two independent frequencies per response and taking \(d=\sum_\ell(a_\ell-a'_\ell)\). With probability \(g\), both frequencies belong to the selected piece for every response. On that event each pair has the same shift and constant term. On a pair of vertices in \(C\) the rational parts of the phases are integral since every \(q_\ell\) divides \(x\). The total residual angle has absolute value at most \(2\pi_{\rm circ}\sum_\ell 2 T |x|/X\le1/8\). Thus the real part of each selected mode on these edges is at least \(1/2\). All the complementary modes are bounded below in the edge average by \(-\beta\pi\). Together these give at least \(g\pi^2/2-\beta\pi\) for the expected squared response on the selected edges, multiplied by the two vertex indicators. This is a lower bound for the full chart's expected weight because the physical squared weight is nonnegative.

Every signed ternary word of grade \(k\) arises as \(v-v'\) with probability \(2^{-k}/\binom nk\). At this grade at most two sign assignments on each support can be native. For two native sign assignments their halved difference is integral and native since the prime is odd. Its squared length equals their number of disagreeing signs. Distinct nonantipodal assignments would give a positive length strictly below \(k\). Each native word has weight one, so removal of at most \(2\binom nk\) from the total proves the result.

### Which windows contain such a vertex set?

If the physical chart covers the whole signed ternary grade in a progression \(a+h[-X,X]\), no assumption on the cheaper grades is needed. For each coordinate choose two grade-\(k\) words differing only in the sign there. Subtract their written progression coordinates to obtain an integer \(b_i\), with \(|b_i|\le2X\) and \(h b_i=2\sigma(e_i)\bmod p\). The cube-vertex readings \(s(v)=\sum_i b_i v_i\) occupy an integer interval of length at most \(4nX\). Partition that interval by residue modulo \(2L\) and into adjacent subintervals of length at most \(2X/[32\pi_{\rm circ}m(1+T)]\). If that width is below one, use singleton integers. There are \(O(nm(1+T)L)\) bins, so one has density at least their reciprocal. For two vertices of that bin take \(x=(s(v)-s(v'))/2\). This gives the required difference conditions. When \(k=\Theta(n)\) and \(J,Q,T,m\) have \(m\log(JQ)+\log(1+T)=o(k)\) and \(\log m=o(k)\), the bound is \(\binom nk 2^{k-o(k)}\). This includes a polylogarithmic copy count and quasipolynomial parameter sizes.

For a proper chart, a sufficient alternative is that it contains every grade-\(k\) ternary word with \(h^{-1}\sigma(y)\) represented in a centered interval of radius \(W\) about zero. At a vertex use its centered field representative for \(h^{-1}\sigma(v)\) and bin it modulo \(L\) and at width \(\min(W,X/[32\pi_{\rm circ}m(1+T)])\). With a positive width \(D\) this gives \(\pi^{-1}=O(L(1+p/D))\), also valid for \(D<1\) by singleton bins. Extra homogeneous additive restrictions may be enforced by recording their combined value on vertices, dividing the guaranteed density by at most the size of their combined image. The quantitative bound gives the exact loss for these additional windows. Different physical partitions which destroy the vertex-set hypothesis, conditional nonlinear tags, and other ways of contracting unrestricted dilations remain outside this bound.

The lower bound also controls the normalized success probability when the chart includes arbitrary integer digits. The halved-difference argument proves that every fixed absolute digit vector of squared energy \(k\) admits at most two native words. There are at most \(\binom{n+k}{k}\) possible absolute vectors, by nonnegativity and the bound on their ordinary coordinate sum. For \(k\le n/12\) one has \(\binom{n+k}{k}/\binom nk\le(13/11)^k\) by the product of the \(k\) termwise ratios. Thus a foreign lower bound of \(\binom nk 2^{k-o(k)}\) implies native mass at most \((13/22)^k 2^{o(k)}\) in the normalized state on the full exact grade, counting every native word with any magnitudes. This estimate applies to the positive frequency mixtures with the specific bounded-curvature structure and difference-window hypothesis proved above.
