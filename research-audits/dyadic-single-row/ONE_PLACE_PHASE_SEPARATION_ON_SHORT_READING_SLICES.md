# One-place phase separation on short reading slices

Let \(K=\mathbb Q(\zeta_{2n})\) have dyadic degree \(n\ge4\), \(\sigma(\zeta)=\zeta^5\), and \(I\) be a fractional unary ideal with invariant metric \(q(x)=\operatorname{av}(\alpha x\bar x)\). Put \(m=n/2\), \(g=(NI)^{2/n}\operatorname{GM}(\alpha)\). In one embedding from each complex-conjugate pair use
\[
 Y_j(x)=\big(\sqrt{j(\sigma\alpha)}\,j(\sigma x),\sqrt{j(\alpha)}\,j(x)\big)\in\mathbb C^2.
\]
The map also acts real-linearly on the completed word space. The one-place Hopf reader communicated by the independent audit group uses sine tolerance \(d_n=1/(2(8n)^m)\) at a selected embedding of a minimum. The results below concern acquisition of such a center. They use the actual source ideal and its physical metric.

## Distinct source lines have a one-place separation

If \(x,z\in I\setminus\{0\}\) and \(z\notin x\operatorname{Fix}(\sigma)\), then \(\delta=(\sigma x)z-x(\sigma z)\) is a nonzero member of \(I\,\sigma I\). Thus \(|N_K\delta|\ge (NI)^2\). With \(W_j=|\det(Y_j(x),Y_j(z))|\), this gives \(\prod_j W_j\ge g^m\). Also \(\sum_j\|Y_j(v)\|^2=2m q(v)\). Multiplying the two vector lengths, applying Cauchy–Schwarz and taking arithmetic means bounds the geometric mean of their products by \(2\sqrt{q(x)q(z)}\). Since the sine of an angle is at most one, at **each** site
\[
 \sin\angle(Y_j(x),Y_j(z))\;\ge\;
       \left(\frac{g}{2\sqrt{q(x)q(z)}}\right)^m .                 \tag{1}
\]
For the determinant itself, omit a specified site \(j\) in the same arithmetic-mean bound, giving
\[
 W_j\ge g^m\left(\frac{m-1}{2m\sqrt{q(x)q(z)}}\right)^{m-1}
     \ge \frac{g^m}{\mathrm e(2\sqrt{q(x)q(z)})^{m-1}} .          \tag{2}
\]
These are statements about one actual place, with no average-case assumption on the ideal or a random first.

In particular for a first \(x\), \(q(x)\le ng\) by the cube form of Minkowski's bound. An input portfolio of original words \(z\) of squared length at most \(16ng\) gives a center within \(d_n\) of \(Y_j(x)\) only if \(z\in x\operatorname{Fix}(\sigma)\): the distinct-line lower bound is already \((8n)^{-m}=2d_n\). The same conclusion holds if the numerical center deviates from the seed direction by strictly less than \(d_n\), by the triangle inequality for the sine distance on complex lines. A seed sharing the exact line can be used directly: intersect that line with \(I\) in the original coordinates and solve its Gaussian, ordinary rank-two shortest-vector problem. [Original small-field section readout](PRESCRIBED_PROFILES_AND_THREE_TERM_EQUATIONS_FOR_THE_HALF_FIELD_PHASE.md)

## Continuous affine slices of a few integral readings

Assume now that the ordinary physical lattice \(L=(I,q)\) is integral and unimodular, hence \(g=1\). Choose \(k\) independent integral readings with Riesz vectors \(w_1,\ldots,w_k\in L^\#=L\). Let \(P\) be their real span and \(\Delta=\det(\langle w_i,w_j\rangle)\), with \(\Delta=1\) for the empty family. Suppose \(k=o(n)\) and \(\log\Delta=o(n)\), as holds uniformly for a polylogarithmic number of readings of polynomial norm. The following implication holds for all sufficiently large \(n\) in this regime.

Let \(x\) be any original first, \(\mu=q(x)\). Give the readings their **correct exact labels** on \(x\). If the entire continuous affine slice at grade \(\mu\) has one-place Hopf directions within \(d_n\) of one center at any specified site, then \(x\in P\). Only nonzero local pairs need to be tested. The converse holds: when \(x\in P\), the exact-grade slice consists just of \(x\), the computable least-norm lift of the labels. The implication also holds if the enclosure was proved for the closed ball through that grade.

For proof suppose \(x\notin P\), put \(p=\operatorname{proj}_P x\), and let \(r_0=\|x-p\|\). The Schur complement of the Gram matrix on \(w_1,\ldots,w_k,x\) gives \(r_0^2\Delta\) as a positive integer, so \(r_0\ge\Delta^{-1/2}\). The kernel lattice \(U=L\cap P^\perp\) has ordinary dimension \(b=n-k\) and covolume at most \(\sqrt\Delta\). Indeed the primitive section \(A=L\cap P\) has covolume at most \(\sqrt\Delta\), and orthogonal projection of \(L\) onto \(P\) is \(A^\#\). To see surjectivity, extend each integral functional on the primitive subgroup \(A\) to \(L\) and use unimodularity. Orthogonal determinant multiplicativity then gives \(\operatorname{covol}(U)=\operatorname{covol}(A)\).

The first two successive minima of \(U\) have length at least one. Minkowski's second theorem and the cube inside the Euclidean unit ball give \(\prod_{i\le b}\lambda_i(U)\le b^{b/2}\sqrt\Delta\). Hence \(\lambda_3(U)^2\le b^{b/(b-2)}\Delta^{1/(b-2)}\le2n\) eventually. Of three independent vectors through this radius, one \(z\) is outside \(x\operatorname{Fix}(\sigma)\), since that Gaussian line has ordinary dimension two. This use of a short kernel word is existential and adds no acquisition oracle to the implication.

In the continuous affine slice the two points \(x_\pm=p\pm r_0z/\|z\|\) have exactly the prescribed labels and exactly the original grade \(\mu\). If the claimed enclosure held, the directions of both their local pairs would be within \(2d_n\) of the pair of \(x\), by the triangle inequality. For a zero local pair the corresponding wedge bound holds as well. As each pair has norm at most \(\sqrt{2m\mu}\), subtracting their two determinants with \(Y_j(x)\) gives
\[
       \frac{r_0}{\|z\|}\,W_j\le 4m\mu d_n .
\]
But (2), \(\mu\le n\), \(\|z\|^2\le2n\) and \(r_0\ge\Delta^{-1/2}\) would imply
\[
 d_n\ge\frac{\Delta^{-1/2}}{4\mathrm e\, mn\sqrt{2n}\,(2\sqrt2\,n)^{m-1}} .
\]
Dividing the right side by \(1/(2(8n)^m)\) gives an exponentially growing quantity: \((8/(2\sqrt2))^{m-1}\) dominates \(\sqrt\Delta=\exp(o(n))\) and the polynomial factors. This contradiction proves the implication.

Thus the continuous enclosure criterion, if used with such a bank, can be processed by direct original-section search. For each proposed set of readings find \(L\cap P\) by exact linear equations and HNF and solve SVP in its dimension \(k\), costing \(2^{O(k)}\operatorname{poly}(\beta)\) per set. If any minimum-bearing branch met the criterion, its section contains a global first; checking every proposed section then returns an original shortest word. A portfolio of polylogarithmic subsets of a polynomial reading bank can be enumerated in quasipolynomial time. Existence of a passing section on arbitrary inputs remains open. Conditioning the **discrete** affine fiber more tightly than its continuous exact-grade slice, reading actual high-degree features, or using large-determinant measurement rows are separate ways to seek additional phase information.

## The number of centers for one continuous fiber

The same proof gives an exponential lower bound on the number of centers required to cover one such whole fiber when \(x\notin P\). Since the difference of the two determinants with \(Y_j(x)\) has absolute value \(2r_0W_j/\|z\|\), at least one of \(x_+,x_-\) makes an angle with sine at least
\[
             D_* = \frac{r_0 W_j}{2m\mu\|z\|}
\]
with \(Y_j(x)\). Join \(x\) to this point by a great-circle arc in the affine sphere centered at \(p\); its residual real dimension \(b\) is at least three. The two components of its local pair are analytic functions of the arc parameter (constants plus sines and cosines). At an isolated common zero, dividing by the common lowest vanishing order extends the projective direction continuously. The pair is nonzero at both endpoints. Consequently the closure of the actual nonzero local directions on the arc contains directions at every sine distance from zero to \(D_*\) relative to the direction at \(x\). A finite cover by closed caps of sine radius \(d_n\) covers this closure. Each cap covers a distance interval of length at most \(2d_n\) by the triangle inequality. The cover therefore needs at least \(D_*/(2d_n)\) centers. By (2) and the preceding bounds this is \(\exp(\Omega(n))\) for \(k=o(n)\) and \(\log\Delta=o(n)\). This counts terminal caps even in a hierarchical mesh; it leaves open symbolic processing of the cover and selection using actual lattice points alone.
