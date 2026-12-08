# Spread of affordable Hermitian profiles in typical dyadic ideal classes

Alexander Kolpakov

Let \(n\ge4\) be dyadic, \(K=\mathbb Q(\zeta_{2n})\), \(F=K^+\), and \(d=n/2\). Write \(\mathcal H=\{[J/\bar J]\}\) for the image in the ideal class group of \(K\). For any unitary representative \(I=J/\bar J\), each \(0\ne w\in I\) has a totally positive integral profile \(h=w\bar w\in O_F\). Write \(h_i\) for its \(d\) real embeddings in unnormalized coordinates. The canonical squared cost is \(q(w)=d^{-1}\sum_i h_i\). All logarithms below are natural.

Outside a fraction \(e^{-\Omega(n)}\) of \(\mathcal H\), every such profile with \(q(w)\le n\), simultaneously for every unitary representative, satisfies
\[
   \#\{i:h_i\le T\}\ \le\
      \frac{C n}{\log(n/(T+\sqrt n))}\qquad (0\le T<n-\sqrt n).
   \tag{1}
\]
At \(T=n^{7/8}\) the count is \(O(n/\log n)\), hence less than \(d/8\) for sufficiently large \(n\). The involution \(\tau:\zeta\mapsto-\zeta\) pairs the real embeddings without fixed points. On the same classes, every affordable profile has at least \(d/4\) disjoint pairs \((i,j)\) with
\[
       \min(h_i,h_j)\ge\epsilon n,\qquad
       |h_i-h_j|\ge\epsilon n,\qquad h_i+h_j\le16n
   \tag{2}
\]
for an absolute \(\epsilon>0\). The word and the pair locations may depend on the class.

## Weighted volume and ideal divisors

The earlier class count supplies the centered cell for \(O_F\), the ideal-divisor bound per profile and \(|\mathcal H|\ge n^{d/2}e^{-O(n)}\). It also bounds mean distance from a proper real subfield. Here the weights count the small entries and pair differences that can coexist on one profile. [Real embedding cells, divisors and relative class numbers](../../IDEAL_CLASS_MINIMUM.md)

Write \(L(t)=\log^+(n/(|t|+\sqrt n))\), where \(\log^+a=\max(0,\log a)\). Consider separately the two deficits
\[
     D(h)=\sum_i L(h_i),\qquad D_\tau(h)=\sum_{\{i,j\}} L(h_i-h_j).
\]
For either deficit, denoted by \(D_*\), and any fixed \(0<\lambda<1\), we have
\[
 \sum_{\substack{h\in O_F,\ h\ \mathrm{totally\ positive}\\\sum_i h_i\le dn}}
               e^{\lambda D_*(h)} \ \le\ n^{d/2}e^{O_\lambda(n)} .
 \tag{3}
\]

Indeed the basis consisting of \(1\) and \(\zeta^j+\zeta^{-j}\) for \(1\le j<d\) is orthogonal in normalized real embeddings, with lengths \(1,\sqrt2,\ldots,\sqrt2\). In unnormalized coordinates its centered cell has volume \(V=n^{d/2}/\sqrt2\) and Euclidean radius \(O(d)\). Every cell displacement \(\delta\) therefore has \(\sum_i|\delta_i|=O(d\sqrt n)\). The scalar inequality
\[
          L(t+u)\ge L(t)-\log(1+|u|/\sqrt n)
\]
shows \(D_*(h+\delta)\ge D_*(h)-O(d)\) throughout the cell. For pair differences use \(\sum_{\{i,j\}}|\delta_i-\delta_j|\le\sum_i|\delta_i|\). Cells for the profiles in (3) have disjoint interiors and lie in \(\sum_i|y_i|\le2dn\) for large \(n\).

On this ball majorize the indicator by \(\exp(2d-\sum_i|y_i|/n)\). For the first deficit the resulting integral factors into one-dimensional integrals. Each is bounded by
\[
   n\int_{\mathbb R}e^{-|v|}\max(1,|v|^{-\lambda})\,dv=O_\lambda(n).
\]
For the second deficit each pair contributes at most
\[
 n^2\int_{\mathbb R^2}e^{-|u|-|v|}\max(1,|u-v|^{-\lambda})\,du\,dv
       =O_\lambda(n^2).
\]
The marginal density of \(t=u-v\) before normalization is \((1+|t|)e^{-|t|}\), and \(\lambda<1\) makes the singularity integrable. Both full integrals are at most \(n^d e^{O_\lambda(d)}\). Dividing by the cell volume and including the weight loss \(e^{O_\lambda(d)}\) gives (3).

For a realized profile \(h=w\bar w\), the integral ideal \(B=(w)I^{-1}\) divides \((h)=B\bar B\) and specifies the class \([I]=[B]^{-1}\). Since the mean of \(h\) is at most \(n\), its absolute norm in \(K\) is at most \(n^n\). Every odd prime ideal has norm at least \(2n+1\), so the sum of the odd valuations is \(O(n)\). The unique dyadic prime has exponent at most \(n\log_2 n\). Thus there are at most \(e^{O(n)}\) possible ideal divisors, counting every possible represented class for this \(h\). The same bound holds for profiles \(h=\alpha w\bar w\) of positive integral invariant metrics, since \(\alpha I\bar I\) is integral and \(B\bar B\) still divides \((h)\). [Integral metric divisor identity](../../IDEAL_CLASS_MINIMUM.md#which-classes-a-field-element-can-represent)

For either deficit, the fraction of classes in \(\mathcal H\) admitting any profile with deficit at least \(a\) is therefore at most \(\exp(O_\lambda(n)-\lambda a)\). Take \(\lambda=1/2\) and \(a=Cn\) for sufficiently large absolute \(C\). A union bound gives \(D(h),D_\tau(h)\le Cn\) simultaneously on the stated classes. Applying the first deficit to all \(h_i\le T\) proves (1). The second gives the same bound for the number of unordered pairs with \(|h_i-h_j|\le T\). These statements apply to every nonzero affordable word in each integral metric just described.

## Separated pairs and the geometric mean

Choose a fixed \(\epsilon>0\) small enough that both bounds at \(T=\epsilon n\) are at most \(d/16\) for large \(n\). At most \(d/16\) pairs contain an entry at most \(\epsilon n\), and at most \(d/16\) have difference at most \(\epsilon n\). Since \(\sum_i h_i\le dn\), at most another \(d/16\) have sum exceeding \(16n\). Removing all three sets from the \(d/2\) pairs leaves at least \(d/4\), proving (2).

In particular the product of the arithmetic-to-geometric mean ratios satisfies
\[
 \log\prod_{\{i,j\}}\cosh\!\left(\tfrac12\log(h_i/h_j)\right)
   =\sum_{\{i,j\}}\log\frac{h_i+h_j}{2\sqrt{h_i h_j}}
   \ \ge\ \frac d8\log\frac1{1-(\epsilon/16)^2}
   =\Omega(n).
\]
Each factor is at least one. On a retained pair \(|h_i-h_j|/(h_i+h_j)\ge\epsilon/16\). This product counts each unordered real pair once. A product over complex embeddings of the standard half-degree cyclotomic field counts each pair twice and has twice this logarithm.

## Unclipped geometric mean and field norm

There is an absolute \(c>0\) such that, except for an \(e^{-\Omega(n)}\) fraction of \(\mathcal H\), **every** nonzero affordable profile above satisfies
\[
                 \operatorname{GM}(h)
                 =\left(\prod_{i=1}^d h_i\right)^{1/d}\ge c n .
                 \tag{4}
\]
In particular, in the canonical metric on a unitary ideal, every \(0\ne w\in I\) with \(q(w)\le n\) has
\[
                   |N_{K/\mathbb Q}w|
                    =N_{F/\mathbb Q}(w\bar w)\ge(cn)^{\,n/2}.
\]
This last identity uses the canonical profile. The profile bound (4) itself also covers the integral metrics in the divisor argument above.

The input to the count is the following bound uniform in positive real scales \(b_i\) of product one:
\[
       \#\{z\in O_F:d^{-1}\textstyle\sum_i b_i|\sigma_i z|\le T\}
                     \le [C(1+T/\sqrt d)]^d .                 \tag{5}
\]
In the RMS metric \(d^{-1}\sum_i |z_i|^2\) the twisted real lattice has covolume \(2^{(d-1)/2}\). Its extension to \(O_K\), with each \(b_i\) applied to the corresponding complex coordinate, has determinant one. The irreducible isometric \(\zeta\)-action gives stability, since the maximal subspace of least normalized determinant is invariant. The stable covering theorem and the bounded isotropic constant give covering radius \(O(\sqrt d)\) for the extension. Approximate a real target \(y/2\) there and take relative trace. This gives a point of the twisted \(O_F\) within \(O(\sqrt d)\) of \(y\), since trace commutes with these scales. The Voronoi cells of points counted in (5) lie in the mean-absolute ball of radius \(T+O(\sqrt d)\); its normalized Euclidean volume is \(2^d d^{d/2}(T+O(\sqrt d))^d/d!\). Dividing by the covolume proves (5). This is the earlier twisted-ideal count with ideal \(O_F\). [Twisted real ideal count](SHORTEST_PROFILE_TWISTED_BOX_COUNT.md#counting-a-twisted-real-ideal) · [Independent normalization audit](PROFILE_RATIO_DENOMINATOR_AUDIT.md#stronger-bounds-and-a-shorter-covering-proof) · [Regev–Stephens-Davidowitz, Theorem 6.7](https://arxiv.org/pdf/1611.05979#page=32) · [Klartag–Lehec](https://doi.org/10.1007/s00039-025-00718-w)

For an affordable integral profile put \(x_i=\log(h_i/n)\) and \(L=-d^{-1}\sum_i x_i\). Its mean is at most \(n\), and the positive integer \(N_{F/\mathbb Q}h\) is at least one. Hence \(0\le L\le\log n\). In a bin \(j=\lfloor L\rfloor\) let \(k_i=\lfloor x_i\rfloor\). Using \(\sum_i x_i^+\le\sum_i h_i/n\le d\) gives
\[
           \sum_i |k_i|\le d+\sum_i|x_i|
                    \le d(3+L)\le d(j+4).
\]
Stars and bars, including the signs, therefore gives at most \(2^d\binom{d(j+5)}d\le[C(1+j)]^d\) integer shapes. For one shape let \(u_i=n e^{k_i+1}\) and \(U=(\prod_i u_i)^{1/d}\). Then \(h_i\le u_i\) and \(U\le e\,\operatorname{GM}(h)\le e n e^{-j}\). Apply (5) with \(b_i=U/u_i\). All entries of the twisted box are bounded by \(U\), and the scale product is exactly one. The number of profiles in the bin is at most
\[
                 [C(1+j)(1+\sqrt n\,e^{-j})]^d .             \tag{6}
\]

For \(C_0\le j\le\tfrac12\log n\), divide (6) by \(n^{d/2}\) to obtain at most \([C(1+j)e^{-j}]^d\). For \(j>\tfrac12\log n\) the ratio is at most \([C(1+\log n)/\sqrt n]^d\). The divisor and class-count factors above cost \(e^{O(n)}\), and there are at most \(1+\lfloor\log n\rfloor\) bins. Choose the fixed integer \(C_0\) large enough to absorb those factors. The fraction of classes admitting any profile in these bins is \(e^{-\Omega(n)}\). Every remaining nonzero affordable profile has \(L<C_0\), proving (4) with \(c=e^{-C_0}\). It also has the unclipped deficit bound \(\sum_i\log^+(n/h_i)=dL+\sum_i\log^+(h_i/n)\le(C_0+1)d\).
