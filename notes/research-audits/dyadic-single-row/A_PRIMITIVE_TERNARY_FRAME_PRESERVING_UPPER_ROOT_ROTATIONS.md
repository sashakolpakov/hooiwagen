# A primitive ternary frame preserving upper root rotations

A dyadic unary shortest-vector problem of degree \(m=2n\) reduces to one Euclidean three-lane split-prime dual over degree \(n\). The input determines a plane containing every minimum. On that plane the induced quadratic form is exactly invariant under the upper cyclotomic mark. A public lower-field model raises the cost of every word outside the plane. If the original normalized squared minimum is \(H\), the new normalized squared minimum is \(\Theta(H(H_0/m)^{1/3})\), where the public model has \(H_0=n^{1-o(1)}\). On explicit inputs with \(H=m^{1-o(1)}\), the bare three-lane row admits deterministic polynomial-bit recovery of all shortest words. For arbitrary inputs, optimizing on the acquired plane is still a unary problem of the original ordinary dimension. The four-lane construction supplied the inverse-prime transport and the comparison with an integral residual. [Four-lane reduction](UNARY_SVP_ON_A_KNOWN_FOUR_LANE_PLANE.md) · [Public Fourier model](CERTIFYING_A_RECIPROCAL_RATIO_ON_THE_SMALLER_PRIME_DUAL.md#a-public-model-for-the-unary-tests)

## An exact frame

Let \(K=\mathbb Q(\zeta)\), \(\zeta=\zeta_{2n}\), for dyadic \(n\ge2\), and \(K'=K(\theta)\), \(\theta^2=\zeta\), of degree \(m=2n\). Write \(R,R'\) for the integer rings. Use normalized trace, so the power basis has the ordinary coefficient norm. Let \(b\in 2O_{K^+}\), positive and at least two at every real place. Define
\[
 s=b(\zeta-1)/2,\qquad r=b(1+\zeta)/2,\qquad
 F=\begin{pmatrix} b&1\\1&s\\0&r\end{pmatrix},\qquad h=(r,-br,bs-1).
\]
Here \(hF=0\). The three maximal minors generate the unit ideal. Every odd prime of \(r\) divides \(b\), since \(1+\zeta\) has norm two. At such a prime and at the dyadic prime, \(bs-1\) is a unit. Thus \(F\) has an integral left inverse, including on fractional-ideal multiples of the cube.

Under \((u,v)\leftrightarrow u+\theta v\), let \(J'=\left(\begin{smallmatrix}0&\zeta\\1&0\end{smallmatrix}\right)\). Direct multiplication gives
\[
 F^*F=(b^2+1)I+(b/2)(J'+J'^*),\qquad
 \omega_b=b^2+1+(b/2)(\theta+\bar\theta).
\]
Consequently \(q_0(F(u,v))=q_{\omega_b}(u+\theta v)\), where \(q_w(x)=\operatorname{Tr}(w x\bar x)/[K':\mathbb Q]\) upstairs. Each upper root orbit has a single grade, exactly. The squared length of the normal at each embedding is the corresponding value of
\[
 D_b=hh^*=b^4+1+b^2(6-\zeta-\bar\zeta)/4 .
\]
For comparison, if a primitive three-by-two integral frame had Gram \(T I\) for a rational integer \(T>1\), reduction at a prime over a divisor of \(T\) would give two orthogonal rank-two spaces in a nondegenerate three-space. For a conjugate pair of places these are the ranges of \(F\) and its conjugate in the common residue field, and at a fixed place use the residue-field involution. Primitivity preserves both ranks. The nonconstant upper weight above permits exact root symmetry.

## The original prime and a checkable plane

Let \(Q'=(q,\theta-\kappa)\) be a completely split odd prime, \(D'=\bar Q'\), and let \(Q,D\) be their contractions to \(K\), with \(a=\kappa^2\) the value of \(\zeta\) at \(Q\). The coefficient dual of \(Q'\) is \(Y=(D')^{-1}\). In the two lower lanes this has polar direction \((1,\kappa)\) at \(D\), by taking coefficient duals of evaluation at \(Q'\). Give the three-lane primal check at \(Q\) the projective row
\[
       c=[b(D)+\kappa:1+s(D)\kappa:r(D)\kappa].
\]
Its Euclidean dual \(X\) lies in \((D^{-1})^3\) with polar direction \(c\) at \(D\). Its squared determinant scale is \(q^{-2/(3n)}\). The graph satisfies \(X\cap FK^2=FY\): the integral left inverse gives the local integrality requirements and, at \(D\), takes the indicated residue direction back to \((1,\kappa)\). Every \(x\in X\) has \(hx\in R\). The pointwise Cauchy–Schwarz inequality gives the physical lower bound
\[
          x\notin FK^2\quad\Longrightarrow\quad
          q_0(x)\ge q_{1/D_b}(hx)\ge \mu_{1/D_b}(R).
          \tag{1}
\]
Thus a certified upper bound below the last minimum confines the entire ball to the plane, with all ties. Within the plane the exact problem is \((Y,\omega_b)\).

From a bare row in the ordered chart, regenerate \(b\) as below. If \(b(D),r(D),c_3\ne0\), compute \(\kappa=b(D)/(r(D)c_1/c_3-1)\); reject zero denominators. Verify its order \(4n\), its square \(a\) and the entire displayed row. One can try all six lane orderings. Sufficiently tall primes give three distinct nonzero signed lane cosets: upstairs at \(Q'\) the underlying elements are \(b+\theta,1+\bar s\theta,\bar r\theta\), where conjugation of the coefficients implements evaluation at \(D\). The last has only an odd arm, while the first two have even arms of different absolute size. Multiplication by a lower root preserves parity. The nonzero differences, including lower root shifts, have house \(O(1+\operatorname{house}(b))\), and the parameters below make its \(m\)-th power smaller than \(q\). The same bound excludes zeros. These are verifiable finite-field tests.

## Choosing the real coefficient from the public prime

Take the public lower Fourier weight \(\alpha_0\), with exact root shell and \(H_0=\mu_{\alpha_0}(R)/\operatorname{GM}(\alpha_0)\); use the cube in the finitely many initial degrees. Choose a fixed reproducible totally positive rational field element \(\omega\in K^+\) within a factor \(1.01\), at every embedding, of \((\alpha_0/\operatorname{GM}(\alpha_0))^{-1/2}\). Thus \(\operatorname{GM}(\omega)\in[1/1.01,1.01]\) and \(\mu_{1/\omega^2}(R)\ge H_0/1.01^2\). For a proposed \(q\), take \(L\) the largest power of two satisfying
\[
                     L^6\le H_0 q^{1/n}/(4096m).
\]
Raising positive quantities to an integer power decides these comparisons exactly. Approximate \(L\sqrt{\omega}\) by \(b\in2O_{K^+}\). For example use the real basis \(1,\zeta^j+\zeta^{-j}\) for \(1\le j<n/2\). Fourier inversion supplies the real coefficients with absolute error below \(1/8\); round a fixed such rational approximation to even integers with a fixed tie rule. The house error is \(O(n)\). The same procedure following sufficiently fine rational scaling constructs the earlier \(\omega\). Approximations may use interval arithmetic with a fixed precision schedule, since evaluating a bounded-error approximation suffices. All field entries, embedding precisions and root-separation margins here have polynomial bit length. The public model, prime and dimension determine these computations. [Constructing the Fourier weights](FOURIER_AMPLIFICATION.md)

Choose the sampler's lower cutoff large enough that \(b/(L\sqrt\omega)\) is between \(0.99\) and \(1.01\) everywhere and \(\min b\ge 2\). Increasing the cutoff makes \(\omega_b/(L^2\omega)\) arbitrarily close to one, since its relative error is \(O(n/(L\min\sqrt\omega))\). Also \(D_b\le 4L^4\omega^2\) at every place. It follows that \(\mu_{1/D_b}(R)>H_0/(5L^4)\). These comparisons can all be verified directly from the regenerated field elements. Minkowski on the weighted upper ideal gives \(\mu_{\omega_b}(Y)\le m\operatorname{GM}(\omega_b)q^{-1/n}\le 3mL^2q^{-1/n}\). Hence (1) excludes every word outside the plane even at twice its first grade. Only fixed constants enter these inequalities. A desired extra relative precision \(2^{-s}\) can be imposed with \(\log q\) polynomial in \(n,s\) and the public-model height.

## Reduction and ties

Write the upper source as a fractional ideal \(I\) with positive rational weight \(\alpha\). Let \(H=\mu_\alpha(I)/(\operatorname{GM}(\alpha)(NI)^{2/m})\), so \(1\le H\le m\). As in the four-lane reduction, first clear the original Gram denominator and price a written incumbent \(B_0\). Prescribe the narrow sampler on \(I^{-1}\) to produce \(D'=d I^{-1}\) with squared shape \(|d|^2\) proportional, to the chosen accuracy, to \(\omega/\alpha\). The graph represents words \(F(d^{-1}x)\) using the two coefficient packets. Their grades have weight \(\omega_b/|d|^2\) on \(I\). The ratio of this weight to \(\alpha\) has spread at most \(\rho=1+1/(16(B_0+1))\) by choosing the sampler precision and the lower prime cutoff in advance. This compensates for the public \(\omega\) before \(q\) or \(b\) is known. The maps are exact and the accepted shape can be checked. [Prescribed prime and narrow shape](NARROW_ARCHIMEDEAN_SPLIT_PRIME_SAMPLING.md)

Let \(l\) be the least placewise ratio. Transformed source grades lie between \(l q_\alpha\) and \(\rho l q_\alpha\). Every transformed minimizer therefore decodes to a source minimizer. Conversely the complete nonzero graph ball through \(\rho\mu(X)\) is exactly the transported original first shell, because \(\rho^2 B_0<B_0+1\) and (1) excludes all outsiders. Unrelated original ties can split within this cap. In contrast every upper root rotation of any graph word has precisely the same raw grade. Taking geometric means gives
\[
       \mu(X)=\Theta(HL^2 q^{-1/n}),\qquad
       \mu(X)/g(X)=\Theta\!\bigl(H(H_0/m)^{1/3}\bigr).
\]
Each implied constant is absolute. Enlarging the lower norm cutoff preserves the estimate because \(L\) follows the attained \(q\). The reduction is zero-error expected polynomial bit time in the original input.

For an explicit acquired family take \(I=R'\) and the public upper Fourier weight of degree \(m\). On the recovered \((Y,\omega_b)\) apply deterministic unit-index generator recovery with target squared shape \(\alpha/\omega_b\), verify \(Y=gR'\), and test the original-model grade-gap spread on \(\omega_b|g|^2/\alpha\). Prescribe the preceding precisions also within that solver's tolerance. The complete shell is then \(F\) applied to the \(2m\) upper root rotations of \(g\); no phase needs to be known. All tests and rejected charts have deterministic polynomial bit cost in the bare input. These examples have normalized minimum \(n^{1-o(1)}\). On a general compiled input, the plane and its exact upper cyclic weight are acquired, but a priced upper unary solver is still required. [Exact generator search on a fractional ideal](RECOVERING_A_PRIME_COFACTOR_WITHOUT_ITS_SCALE.md#a-polynomial-bit-search-on-the-real-line)
