# One fixed preparable shell for all short rotation packets

There is an input-computable **single** grade at which every protected word in the sampled-shell reduction has a noticeable incidence probability. Add two free cyclotomic tracks with different integral quadratic scales. The full uniform state at the chosen grade can be prepared by conditioning an explicit broad Gaussian with inverse-polynomial acceptance. Sampling endpoints at this one grade covers all protected words with high probability. The actual optimizer still has to find the short displacement from an endpoint.

Use the notation and hypotheses of the [sampled-shell reduction](FINDING_SAMPLED_SHELLS_WITH_A_RELATIVE_ROOT_ORBIT_THROUGH_AN_ORIGINAL_MINIMUM.md). In particular \(P\) has ordinary rank \(d\) and fixed native rank, \(q\) is integral, \(B\) bounds the protected working grades, and \(\lambda\ge1\) bounds the largest canonical slope of \(P\) in length units. Both \(B,\lambda\) have fixed polynomial numerical bounds. Take \(n\ge4\) sufficiently large with \(d/n\) fixed, and \(k\mid n\) dyadic of order at most \(O(\log(2n))\). Finitely many smaller dimensions in the original search reduction allow fixed-dimensional exact optimization. The guarantee includes all rational original inputs by passage to their integral primitive section with its exact original objective.

Take an integer \(s\) within a constant factor of \(\max\{\sqrt B, 300\sqrt d\,\lambda,1\}\), rounding upwards and taking at least the displayed bound. On
\[
       \widetilde P=P\perp R\perp R,\qquad
       \widetilde q(U,b,c)=q(U)+q_0(b)+s^2 q_0(c)
\]
use the product of the width-\(s\) physical Gaussians. Thus \(U\sim D_{P,s}\), the \(b_i\) are independent \(D_{\mathbb Z,s}\), and the \(c_i\) are independent \(D_{\mathbb Z,1}\). Write \(\gamma=\mathbb E_{z\sim D_{\mathbb Z,1}}z^2>0\), \(D_0=d+n-4\). Choose an integer \(G\) satisfying
\[
          \left|G/s^2-\bigl(D_0/(2\pi)+n\gamma\bigr)\right|\le2 .
\]
Rational approximations to \(\pi\) and the rapidly convergent one-dimensional sums within \(O(1/(d+n))\) suffice, followed by integer rounding; no exact comparison with a transcendental boundary is needed. In particular \(G=O(ds^2)\). This is \(O(d^2)\) for the ordinary integral unimodular marked problem at \(B=d\).

The grade probability \(\Pr(\widetilde q=G)\) is at least \(1/\operatorname{poly}(n)\). On its **uniform** shell, for every \(0\ne v\in P\) with \(q(v)\le B\), the probability that \(U-v\perp Ev\) is at least \(2^{-O((k+1)\log(2n))}\), where \(E=\mathbb Q(\zeta_{2k})\) acts through the given mark. If it happens, all the points \((U-v+\eta^jv,b,c)\) are on precisely this same shell with precisely the same padding. The distribution and the grade were chosen before \(v\).

## Integer mass at one grade

First we prove a bound that applies to any event \(A\) of the source draw \(U\) with probability at least \(p\), for \(0<p\le1\) and \(H=\log(8/p)=O(\log^2(2n))\). Set \(Y=q(U)+\sum_{i=5}^n b_i^2\). Except with probability at most \(p/2\),
\[
       \left|Y/s^2-D_0/(2\pi)\right|\le C\bigl(\sqrt{D_0H}+H\bigr)       \tag{1}
\]
with an absolute \(C\). For details, the dual of \(P\perp\mathbb Z^{n-4}\) has minimum length at least \(1/\lambda\). This follows for \(P^\#\) by duality of the canonical slopes and the lower bound on the normalized determinant of every rank-one sublattice. Packing in annuli of this spacing gives \(\rho^*_{s/\sqrt2}((P\perp\mathbb Z^{n-4})^\#)\le2\), since \(s\ge300\lambda\sqrt d\) and \(D_0\le2d\). For \(|t|\le1/4\), Poisson summation gives
\[
 \mathbb E e^{\pi tY/s^2}
 = (1-t)^{-D_0/2}
 \frac{\rho_{s/\sqrt{1-t}}^*((P\perp\mathbb Z^{n-4})^\#)}
      {\rho_s^*((P\perp\mathbb Z^{n-4})^\#)}
 \le 2(1-t)^{-D_0/2}.
\]
Here \(\rho_a^*(M)=\sum_{w\in M}e^{-\pi a^2\|w\|^2}\) uses the reciprocal-width convention. The centered exponential moment is at most \(2e^{D_0 t^2}\) since \(-\log(1-t)-t\le2t^2\). Markov's inequality in both directions with \(|t|=\min(1/4,\sqrt{H/D_0})\) proves (1). Consequently \(A\) and the central range (1) occur together with probability at least \(p/2\), with no independence requirement.

For any \(Y\) in (1), let \(h=\lfloor(G-Y)/s^2\rfloor\) and \(r=G-Y-s^2h\). Then \(0\le r<s^2\), and \(|h-n\gamma|\le C'(\sqrt{nH}+H)\) at fixed \(d/n\). For large \(n\), \(h\) is positive. The unscaled four remaining digits satisfy \(\sum_{i=1}^4 b_i^2=r\) with probability at least \(e^{-\pi}(1+s)^{-4}\). Indeed at least one such integer tuple exists and \(\rho_s(\mathbb Z)\le1+s\). [Lagrange's four-square theorem](https://mathweb.ucsd.edu/~ssam/notes/lagrange-4sq.pdf)

For the coarse digits we claim
\[
       \Pr\left(\sum_{i=1}^n c_i^2=h\right)\ \ge\ (n+1)^{-1}e^{-C''H}
                                                                            \tag{2}
\]
up to a fixed positive prefactor. Reveal which \(c_i\) belong to \(\{0,\pm1\}\), and the values outside this set. Write \(l\) for the number of unrevealed entries and \(S\) for the sum of the revealed squares. Conditional on these data the sum of all squares is \(S+\operatorname{Bin}(l,b_*)\) with \(b_*=2e^{-\pi}/(1+2e^{-\pi})\). With probability at least \(1/2\) we have \(l\ge c_*n\) for an absolute \(c_*>0\) and \(|S+l b_*-n\gamma|\le C_*\sqrt n\). The first bound follows from concentration for independent indicators. For the second, \(S+l b_*\) is a sum of independent variables of mean \(\gamma\) and bounded variance, since a one-dimensional Gaussian has finite fourth moment. Chebyshev gives both bounds jointly by increasing \(C_*\) and taking \(n\) sufficiently large.

On this event put \(a=h-S\). Its distance from \(l b_*\) is \(O(\sqrt{nH}+H)\). Thus \(a/l\) belongs to a fixed compact interval inside \((0,1)\). Under binomial parameter \(a/l\) its mass at \(a\) is at least \(1/(l+1)\), since \(a\) is a mode. Changing the parameter to \(b_*\) multiplies this mass by \(\exp[-lD_{\rm KL}(a/l\Vert b_*)]\). Taylor's theorem on that interval bounds the exponent in absolute value by \(C(a-l b_*)^2/l=O(H)\). This proves (2) after averaging. The constants may depend on the fixed degree ratio and the absolute constants of (1).

Multiplying the independent coarse and four-digit probabilities and integrating the event on \(Y\) gives
\[
    \Pr(A,\widetilde q=G)\ \ge\
           \frac{c\,p\, e^{-C''H}}{(n+1)(1+s)^4}.                         \tag{3}
\]
Taking \(A\) certain proves the inverse-polynomial single-grade bound. Taking \(A=\{U-v\perp Ev\}\) and the lower bound \(p=1/[32(1+s\sqrt{kB})^k]\) from the sampled-shell proof gives the claimed incidence even after conditioning on \(G\), since the conditioning probability is at most one. Taking a smaller rational lower bound has the same complexity.

## Actual state and original search

Prepare the three independent Gaussian amplitude states and measure the **total** integer grade, rerunning only if it differs from the written \(G\). All products of ideal amplitudes on the retained shell have exactly the same positive value. The three coordinates of a surviving register therefore form a uniform state on the full shell, with no restriction on the padding digits. Revealing some padding coordinates was only a counting proof. The algorithm never makes those observations when preparing the state. The two free Gaussian factors can be prepared digitwise by finite one-dimensional sums to error \(2^{-\Theta(d)}\) in polynomial time at polynomial numerical width. Chapter 35 prices the source factor with this error. An implementation error of this size divided by the square root of the inverse-polynomial acceptance still allows inverse-quasipolynomial accuracy. Truncating repetitions at a polynomial times the logarithm of the inverse failure probability gives a bounded circuit. [Gaussian preparation contract and source transfer](FINDING_SAMPLED_SHELLS_WITH_A_RELATIVE_ROOT_ORBIT_THROUGH_AN_ORIGINAL_MINIMUM.md)

Repeating endpoint measurement \(2^{O((k+1)\log(2n))}\) times with the packing union bound from the sampled-shell proof gives an endpoint for every protected \(v\) on **this one grade**, with probability at least \(0.99\). For a written endpoint \(U\), all tape equations \(q(U+(\eta^j-1)z)=q(U)\) use the working metric on \(P\). The linear constraints \(\langle U,\eta^jz\rangle=h_j\) can also be acquired as an affine system on each trial by trying the at most \((2B+1)^k\) possible integer autocorrelation values \(h_j=\langle z,\eta^jz\rangle\). In particular if an optimizer for the remaining exact objective is given these affine constraints alone, one passing coset retains a minimum; enlarging a search to the whole coset is safe for that optimization provided zero is excluded. The nonzero condition and exact original grade are verified on every answer. The shell algorithm supplies neither the relevant \(h_j\) nor a general optimizer on the resulting fiber.
