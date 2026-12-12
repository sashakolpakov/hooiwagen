# A modulus-two interpolation certificate for a relative generator

Let \(K=\mathbb Q(\zeta_{2n})\), \(n\ge4\) dyadic, with coefficient norm given by normalized trace and \(R=\mathbb Z[\zeta_{2n}]\). Let \(F=K^+\), \(\tau(\zeta)=-\zeta\), and let \(V=hO_F\), with \(h\) totally positive and hidden. Set \(y=h/\tau h\) and \(A=(V/\tau V)R=yR\). Then \(N_{K/\mathbb Q}(A)=1\). Assume an explicit \(r\in A\) with \(y-r\in2A\). The following calculation checks the interpolation step, including its units and the noncompact ratio distribution.

## The gain in length-normalized determinant

For \(k\ge1\), put \(d=k+1\) and form the marked \(R\)-module
\[
       M=\bigoplus_{j=0}^k(2A)^{-j}(T-r)^j .
\]
Evaluation at \(y\) maps \(M\) to \(R\). The coefficient matrix of the shift from \(T^j\) to \((T-r)^j\) is triangular of determinant one at every embedding, even when the conjugates of \(r\) vary widely. The ordinary coefficient covolume of \((2A)^{-j}\) is \(2^{-nj}\). The whole module therefore gains **\(-k\log 2/2\)** in its log normalized covolume in length units, by dividing \(-n\sum_{j=0}^k j\log2\) by \(nd\). The corresponding squared-norm formula gains \(-k\log2\). A positive ratio-law energy \(1/2\) contributes about \(k/4\) in length units for Vandermonde interpolation, so the modulus gain has the required strict sign.

## An explicit rational stencil using only a log-sum moment

Write \(\mathsf T_j\) for the Chebyshev polynomial of the first kind. Make the following \(d\) polynomials orthonormal at every embedding, in the **untranslated** variable:
\[
   Q_j(T)=(1+T)^k\,\mathsf T_j\!\left(\frac{T-1}{T+1}\right),
       \qquad 0\le j\le k.
\]
They are integer polynomials. To check their determinant, use the intermediate basis \(T^\ell(1+T)^{k-\ell}\), \(0\le\ell\le k\), whose power-basis coefficient matrix is triangular with diagonal one. In that basis the coefficient rows are those of \(\mathsf T_j(2u-1)\). Their leading coefficients are one for \(j=0\) and \(2^{2j-1}\) for \(j\ge1\). Thus the absolute coefficient determinant is \(2^{k^2}\). The metric declaring these rows orthonormal has ordinary volume multiplier \(2^{-k^2}\) on the polynomial coefficient space at each embedding. Combined with the coefficient ideals, the log length-normalized covolume is
\[
              -\frac{k^2}{k+1}\log2-\frac{k}{2}\log2 .
\]
For \(y_\sigma>0\), \(|\mathsf T_j((y_\sigma-1)/(y_\sigma+1))|\le1\). Hence the local evaluation norm is at most \(\sqrt{k+1}(1+y_\sigma)^k\). The sufficient strict test for the first nonzero canonical filtration term to vanish at \(y\) is
\[
  k\,\operatorname{av}\log(1+y_\sigma)+\tfrac12\log(k+1)
      -\left(\frac{k^2}{k+1}+\frac{k}{2}\right)\log2 <0 .
\]
At \(k=127\), module rank \(d=128\), and mean one the left side equals \(127-(186+1/128)\log2=-1.93079079\ldots\). It remains strictly negative whenever the mean is at most \(1+1/256\). For an elementary bound use \(\log2>56/81\) from the first two terms of the series for \(2\operatorname{atanh}(1/3)\). More generally every fixed upper bound \(\operatorname{GM}(1+y)<2\sqrt2\) with fixed multiplicative slack is covered by a sufficiently large fixed \(k\). There is no numerical test on unknown \(y\) in construction of this metric. The filtration supplies a nonzero polynomial of degree at most \(k\) vanishing at \(y\), and factoring lists its candidate roots. The constituent ideals, shift, and fixed polynomial metric have polynomial bit height given \(A,r\). [Evaluation lemma and certified filtration](../../../TRACE_BOUND_EXACT_SVP.md#an-evaluation-lemma-for-the-canonical-filtration)

## What the probability argument requires

For independent unit exponentials \(E,E'\), the variable \(Y=E/E'\) equals \(U/(1-U)\) in law for \(U\) uniform on \((0,1)\). Thus \(\mathbb E\log Y=0\), \(\mathbb E\log(1+Y)=1\), and \(\mathbb E\log|Y-Y'|=-3/2+2=1/2\). The latter uses \(\mathbb E\log|U-U'|=-3/2\) and \(\mathbb E\log(1-U)=-1\). The ratio's first moment is infinite, so the ordinary Wasserstein-1 approximation used for finite-mean models is unavailable here. The displayed Chebyshev gate only uses the exact finite-input identity
\[
     \operatorname{av}\log(1+h/\tau h)
        =\operatorname{av}\log(h+\tau h)-\operatorname{av}\log h .
\]
Here the average of \(\log(\tau h)\) equals that of \(\log h\). For a normalized centered bounded iid coefficient filter, the two distinct nonconjugate Fourier locations in each half-turn pair converge jointly to independent circular Gaussians. Disjoint pairs give the analogous four-location convergence, sufficient by a variance calculation for the empirical weak law of the sums. Thus the two log marginals converge to \(1-\gamma\) and \(-\gamma\) once their tails are controlled. The lower tail of the sum is bounded by the one-filter lower tail; for \(\log h\) use the existing arbitrary-center one-filter small-ball bound down to \(n^{-3/2}\), a union bound at that floor, then integration above it. The upper tails follow from bounded coefficients and Hoeffding. No empirical ratio moment or closeness of pairs of ratios is required. [Fourier and small-ball estimates](../../../RANDOM_INTEGER_FILTER_SVP.md)

At the correct ratio root, \((1+1/y)V=(h+\tau h)O_F\). Its true positive generator has arithmetic/geometric mean ratio converging to \(2e^{\gamma-1}<1.733458\), from the same gamma-shape-two sum law. Apply the older positive-generator trace list there and recover each candidate \(h=(h+\tau h)y/(1+y)\), followed by the exact generator and physical-shell checks. The class concerns hidden free rank one with the compatible marked action and the stated spectral laws. This interpolation calculation imposes no general runtime or shell law on arbitrary invariant metrics.


The [posted ratio-to-sum note](../../../RATIO_TO_SUM_FILTER_ACQUISITION.md) constructs the required \(r\) from the public ideal \(A\). Locally \(\tau\) acts trivially modulo \(2R_{\mathfrak p}\). At the dyadic prime \(v_\mathfrak p(h)\) is even since \(h\in K^+\) and \(K/K^+\) has ramification index two there. The unit \((\pi/\tau\pi)^2\) is one modulo \(2R\), giving \(y=1\) in this local residue ring. The congruence lifts by CRT to \(r\in A\), with \(y-r\in2A\) globally. The posted algorithm also uses a smaller rank-one list-decoding step for the sum. In coefficient norm the distance of \((h+\tau h)/\operatorname{GM}(h+\tau h)\) from the constant \(4/3\) tends to \(\sqrt{2/g_*^2+(2/g_*-4/3)^2}<20/21\), \(g_*=e^{1-\gamma}\), by gamma mean and variance two. Both this test and the alternate trace list are valid on the same good event. In sum the rank-128 ratio filtration and a constant number of fixed-rank sum calls suffice per successful pass. This is an exact algorithm for a \(1-o(1)\) fraction of the stated hidden inputs, with expected quantum \(\exp(O(\log^2 n))\operatorname{poly}(\beta)\) time per good input. No expected bound on exceptional inputs follows.
