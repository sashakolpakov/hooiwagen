# Selecting an attained conductor target by a lower-dimensional closest-vector search

An affine source can select a nonzero conductor reading before any shortest vector is supplied. The nearest attainable reading is computed in the image of the original lattice on the source. A spectral bound then certifies whether that one reading covers the entire physical energy cap. On a degree-eight native input this method names the Gaussian integer \(9-56i\), and the corresponding original section contains a shortest vector. [Exact replay](../code/experiments/native_translated_repair.py)

## Computing a target

Use squared Euclidean length \(q\) in original coordinates. Let \(C=x_0+M\) be an input-specified affine sublattice of the original lattice \(P\). Take a rational linear reading \(T\) with \(T(M)\subseteq P\). In a conductor split one can take \(Tx=t c_k(x)/G\), where a value of \(Tx\) specifies the corresponding lower-field reading \(c_k(x)\). The origin \(Tx_0\) may be nonnative. The attainable image is exactly \(Tx_0+T(M)\), and its integral basis is computable by HNF. [Integral multiplier and affine offset conditions](NATIVE_ANNIHILATOR_FOLD.md)

Let \(z\) be the closest real point to zero on \(x_0+\operatorname{span}_{\mathbb R}M\), and write \(\ell=q(z)\). If \(B\ge\ell\), solve one closest-vector problem in the attainable image to select the value \(r\) closest to \(Tz\) in the original output metric. This CVP has dimension \(s=\operatorname{rank}_{\mathbb Z} T(M)\), independent of the number of possible values of the reading. For bounded \(s\) it can be solved by fixed-dimensional integer optimization of the rational quadratic objective, using ellipsoidal feasibility and binary search with the rational objective denominator cleared. Polynomial dependence on the bit length alone does not make an unbounded \(s\) affordable.

Let \(K\) bound the squared operator norm of \(T\) on the direction space of \(M\). For **every** \(f\in C\) through cap \(B\),
\[
    Tf-r\in P,\qquad
    q(Tf-r)\le U=\big(\sqrt{K(B-\ell)}+\sqrt{q(Tz-r)}\big)^2 .
\]
The first claim follows from attainability of \(r\). The second follows from \(q(f-z)=q(f)-\ell\) and the triangle inequality. If \(U\) is below any certified lower bound on the nonzero squared length in \(P\), **the named equation \(Tf=r\) holds throughout the cap**. At a known first-shell grade \(B=\mu(P)\) it suffices to have \(U<B\). A native coefficient ideal of norm \(p\) supplies the input-only lower bound \(p^{2/n}\) by the field norm and AM–GM. One can also bound the nonzero minimum of the smaller lattice \(T(M)\). The remaining price is the cost of solving the original affine section with its true metric.

There is an independent exact check at low image rank. In an orthonormal basis of \(\operatorname{span}_{\mathbb R}M\), write \(A\) for the restriction of \(T\). A proposed image \(y\in Tx_0+T(M)\) is attained by a **real** point of that cap exactly when
\[
     (y-Tz)^T(AA^T)^+(y-Tz)\le B-\ell ,
\]
where the inverse is taken on the image. Integer feasibility in the original section still needs checking. One can form the same matrix rationally from the Gram matrix of an arbitrary rational basis of the direction space. If the preceding certificate holds, this image ellipsoid contains at most the one named value, since any competing image also gives a nonzero integral difference in \(P\) from \(r\).

## Blind scan on an original prime ideal

Take \(n=8,p=3217,\omega=279,d=4\), with Gaussian lower field. Use the third complementary LLL donor from the [parity-sector experiment](NATIVE_LOCAL_REPAIR.md) and native LLL cap 11. This donor was chosen during earlier exploratory work. The replay checks all four parity sectors, all affordable values of a pin at position zero, then all affordable values of pins at positions \((0,j)\) for \(1\le j<8\). It tries all four conductor readings. It retains translations with native increments and nonnative origin. The Gaussian output metric is a rational scalar times the usual Euclidean metric. Both the nearest image and the projected image ellipsoid are computed in dimension two.

| Pinned coordinates | Input charts | Readings tested | Native increments with foreign origin | Certificates using \(U<p^{2/n}\) | Occupied certificates |
|---|---:|---:|---:|---:|---:|
| One | 28 | 112 | 56 | 12 | 0 |
| Two | 1,036 | 4,144 | 2,072 | 656 | 4 |

The first occupied certificate in the fixed order has even/odd lane parities \((1,0)\), physical pins \(x_0=x_2=-2\), and reading index one. The closest attainable Gaussian value of \(c_1\) is \(9-56i\). Its squared discrepancy bound is below \(5.101183<3217^{1/4}\). The equation reduces the integral rank from six to four. Exact enumeration of the original section gives one word of squared length eleven. The four occupied certificates return four distinct words. Their signed rotations recover all 16 minima. Independent enumeration verifies the minimum and checks every retained section.

On the 668 cap-wide certificates the exact projected ellipsoids have one candidate on 396 and zero candidates on 272. In particular the first occupied ellipsoid contains only \(9-56i\). Direct two-dimensional projection suffices on this example. The unproved step for general inputs is finding an affordable family whose attained image can be priced this way and whose remaining sections cover a minimum at quasipolynomial total cost. Taking the integral affine hull of a switch cube can already lose its useful odd-prime constraints. [Exact sign-cube span calculation](NATIVE_SWITCH_CUBE_REPAIR.md)
