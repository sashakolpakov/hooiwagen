# Exact successive minima with a few large Fourier eigenvalues

Let $R=\mathbb Z[\zeta_{2n}]$ with dyadic $n$, let $I$ have fixed ring rank $r$, and set $N=rn$. Suppose $pR^r\subset I\subset R^r$ in native coefficient coordinates and the input metric has positive Hermitian operator $H$ in those coordinates. Count eigenvalues of $H$ with their **ordinary real multiplicities**. Fix $d$, $p$, and constants $K\ge1$ and $C>0$. For some scale $a>0$ suppose
\[
 H\succeq aI,\qquad
 \#\{i:\lambda_i>Ka\}\le d,\qquad
 \lambda_{\max}\le a\Lambda,\qquad \log(2+\Lambda)\le C\log^2(2n).
\]
On a supplied native chart the entire shortest shell and all successive minima with witnesses take **deterministic classical** $N^{O(\log N)}\operatorname{poly}(\beta)$ bit time. For a **hidden binary chart** with $p=2$ the same outputs take **zero-error expected quantum** time of this order from $(G,J)$ alone, provided $K<(9+\sqrt{17})/8$ with fixed slack. The marking in this statement acts as the native scalar shift. There are no assumptions on the binary code's rate or hull. Constants may depend on $p,d,r,K,C$. The same proof gives quasipolynomial time if $\log(2+\Lambda)$ is bounded by any fixed power of $\log(2n)$.

## Finding a complete cap

Let $P$ be the real orthogonal projection onto the eigenspaces above $Ka$. Consider the $\binom{n}{k}$ vectors that are sums of $k$ different coefficient unit axes on one chosen native lane. Their projections lie in a $d$-dimensional ball of radius $\sqrt{k}$. A cover by sets of diameter $\sqrt{k/\Lambda}$ needs at most $(1+4\sqrt\Lambda)^d$ sets by the standard disjoint-ball packing argument. The same bound holds if the actual exceptional space has smaller dimension. When $\binom{n}{k}$ exceeds this number, two distinct sums have difference $x$ with
\[
      \|x\|_0^2\le2k,\qquad \|Px\|^2\le k/\Lambda .
\]
Thus $px\in I$ is nonzero on this lane and $q(px)\le ap^2(2K+1)k$. Rotation by $\zeta$ gives $n$ independent words with that bound, by irreducibility and metric invariance. Apply the argument on each lane to get $N$ independent words. Taking $k=O(1+\log n)$ suffices since $\binom{n}{k}\ge(n/k)^k$. The constant follows from the stated bounds on $\Lambda$ and $d$. For the finitely many remaining small degrees use the $N$ words $pe_i$, whose squared lengths are bounded by $ap^2\Lambda$. A fixed larger cap constant then covers those degrees as well.

On a known chart enumerate the integer coefficient ball of squared radius $O(1+\log n)$, testing membership and evaluating the true metric. More explicitly, compute a dyadic $a_0\le\lambda_{\min}(H)<2a_0$ by exact inertia tests and use a physical cap $2a_0 p^2(2K+1)k$ in large degrees. The coefficient ball of squared radius equal to this cap divided by $a_0$ contains every affordable word. Sort by physical cost and greedily select independent words. An alternative implementation doubles the radius until the retained physical ball has full rank, with every candidate certified by the same lower spectral bound. This argument uses the projections only to prove coverage. Their centers and the colliding sums are never an input to the algorithm.

## Recovering the binary coefficient metric

Use the coupled lattice and canonical-filtration proof of [the matrix graph criterion](SCALAR_GRAPH_CODE_SVP.md). Its geometric-mean separation inequality is
\[
             p\operatorname{GM}_{\sigma} m_\sigma<\sqrt{1-\rho^2},\qquad
       m_\sigma=\lambda_{\max}(H_\sigma/s+sH_\sigma^{-1}-2\rho I).
\]
Choose a fixed $K'$ strictly between $K$ and the binary condition-number threshold. For $s$ near $a\sqrt{K'}$, a rational $0<\rho<1$ and a sufficiently fine relative scale mesh give a fixed bound $m_0$ on the ordinary bulk with $pm_0<\sqrt{1-\rho^2}$, exactly as in the uniform spectral proof. At each exceptional embedding, the maximum is at most $C_1\Lambda m_0$ for a constant $C_1\ge1$. At most $d$ embeddings are affected. Hence the geometric mean is at most $m_0(C_1\Lambda)^{d/n}$, which tends to $m_0$ from above or faster. For an effective constant lower threshold on $n$ the strict separation holds. The unknown scale is accessible because $g=(\det G)^{1/N}$ satisfies $a\le g\le p^2 K a\Lambda^{d/N}$. A fixed rational mesh relative to a dyadic approximation of $g$ suffices. Each trial has polynomial written bit size. For the finitely many smaller degrees exact SVP and successive minima take polynomial bit time at fixed ordinary dimension, for example via exact ball enumeration in a reduced basis on these bounded-condition binary inputs.

The winning graph trial supplies the coefficient Gram $G_0$ in the input basis. For each candidate compute the same lower dyadic bound $a_0$ on the smallest generalized eigenvalue of $(G,G_0)$. Recover roots of the binary hull $I\cap2I_{G_0}^{\#}$ in metric $G_0/2$. Each verified root $w$ gives the integral covector $z=G_0 w/2$ in the written dual coordinates. On the true candidate the roots include all $2e_i$, so these covectors include $N$ independent vectors of squared dual length at most $1/a_0$. Select any such independent set after checking integrality and lengths. Enumerate the lattice dual to its span through the physical cap above and filter by original membership. The reversed dual basis has all Gram--Schmidt lengths at least $\sqrt{a_0}$, giving $N^{O(1+\log n)}\operatorname{poly}(\beta)$ nodes. A full-rank result certifies every successive minimum and the whole first shell. Repeat bounded quantum trials until these verifiable conditions pass. The true trial passes with fixed probability; unsuccessful trials cannot give an incorrect answer. [Binary hull roots](BINARY_HULL_FRAME_RECOVERY.md) · [Primal enumeration from dual words](DUAL_ORBIT_TRACE_SVP.md)

With arbitrary written height, even one exceptional conjugate pair on an explicitly given free coefficient lattice suffices to encode the original problem. In this positive result the logarithmic bound on height pays for the complete physical cap. [One-place equivalence](ONE_HOT_FOURIER_PLACE.md)

## A bound on the product of the large eigenvalues suffices

Replace the count and height assumptions by the single inequality
\[
         E=\sum_{i=1}^N \log^+(\lambda_i/(Ka))\le C\log^2(2n),
         \qquad \log^+ x=\max(0,\log x).
\]
Again assume $H\succeq aI$. The same known-chart and hidden-binary conclusions hold, including for polylogarithmic ring rank with quasipolynomial running time. This condition allows many eigenvalues slightly above $Ka$.

For coverage apply $D=(H/a-2K I)_+^{1/2}$ to the $k$-site vectors divided by $\sqrt k$. The image lies in an ellipsoid with positive axes $b_i=\sqrt{\lambda_i/a-2K}$ when $\lambda_i>2Ka$. Its dimension $d'$ is at most $E/\log2$. It admits a cover by sets of diameter one with at most $2^{d'}\prod_i(1+4b_i)$ centers: a maximal $1/2$-separated set packs disjoint $1/4$-balls, and the enlarged ellipsoid lies in $2\operatorname{diag}(b_i+1/4)$ times the unit ball. Its log covering number is $O_K(E)$, since each retained $\log(\lambda_i/(Ka))>\log2$. Two sums in the same set give a nonzero difference $x$ with $q(px)\le ap^2(4K+1)k$. This yields the same cap on all successive minima using $k=O(1+\log n)$.

For graph recovery, clip each eigenvalue to $Ka$ from above. For $f(t)=t+t^{-1}-2\rho$ one has
\[
       \left|\frac{d\log f(t)}{d\log t}\right|\le(1-\rho^2)^{-1/2}.
\]
This follows by setting $t=e^u$ and squaring the inequality for $|\sinh u|/(\cosh u-\rho)$. On undoing the clipping the multiplicative increase of the geometric mean of the embeddingwise maxima is at most $\exp(E/[n\sqrt{1-\rho^2}])$. It tends to one. Also $g/a\le p^2 K\exp(E/N)$, which makes the same scale grid valid. The cap and verification remain as before. For polylogarithmic $r$, the input-metric graph and root acquisitions have the rank dependence stated in the [matrix proof](SCALAR_GRAPH_CODE_SVP.md); final enumeration costs $N^{O(1+\log n)}\operatorname{poly}(\beta)$ independently of $r$.

## Can a change of chart always make the logarithmic bound hold?

There are free rank-two self-dual examples where every binary chart has distortion budget at least linear in $n$, even allowing an arbitrary choice of scale $a$. Take $L=U\perp\bar U$ with $U\bar U=R$ from the metric-uniform class bound, so $\mu(L)>c n$, the determinant is one and the module is free by cancellation of the two Steinitz classes. Set $E_-=\sum_i\log^+(a/\lambda_i)$ and use the previous $E$ for the upper excess. If $E+E_-\le\epsilon n$, determinant one implies $a\le\exp(E_-/N)$ in every native chart, since the index factor is at least one. The collision proof on one native lane needs only the upper excess. Fix a sufficiently small constant $\delta>0$ such that $2p^2(4K+1)\delta<c$ and take $k=\lfloor\delta n\rfloor$. Then $\log\binom nk\ge k\log(n/k)$. For sufficiently small fixed $\epsilon>0$ this exceeds $O_K(E)$, and $a<2$. The resulting nonzero word costs less than $cn$, a contradiction. Thus optimizing the native chart and the global scalar together cannot enforce a sublinear two-sided budget on this family. This is a restriction of the spectral algorithm, not a complexity lower bound for the inputs. [Large minimum in unitary classes](IDEAL_CLASS_MINIMUM.md) · [Free rank-two construction](BINARY_CHART_DETERMINANT_REWEIGHTING.md)

The cap argument on a **supplied chart** needs only the marking on the metric lattice and $p\mathbb Z^N\subset I\subset\mathbb Z^N$ in the ordinary native axes. Let $S$ be the rational span of all words through the claimed physical cap. It is $J$-invariant. If proper, its codimension is at least $n$ by irreducibility of $X^n+1$. Choose $n$ native coordinate axes independent modulo $S$. The collision argument on these axes yields a nonzero difference outside $S$ whose $p$-multiple lies inside the cap. This contradiction proves full rank. Obtaining an unknown chart by the embeddingwise geometric-mean argument still uses mark compatibility.

A sharper enumeration bound pays for small eigenvalues as well by applying interlacing to every partial assignment's Schur complement. It also yields deterministic polynomial time on a supplied chart when the total logarithmic excess is $O(\log n)$. [Two-sided theorem and exact fixture](FOURIER_EXCESS_BUDGET.md)
