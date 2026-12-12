# An explicit winning hyperplane for every fixed-rank marked input

Fix \(t\ge1\) and let \(L\) be any rank-\(t\) projective lattice over \(R=\mathbb Z[\zeta_{2n}]\) with positive invariant rational metric. Let \(N=tn\), \(g(L)=\operatorname{covol}(L)^{2/N}\) and \(H_L=\mu(L)/g(L)\), in squared units. There is an expected classical polynomial-bit reduction to the **ordinary coefficient metric** on a rank-\((t+1)\) native prime dual \(X\). From its row and prime alone one recovers a field hyperplane and a public cap covering every shortest word. Every nonzero word through that cap belongs to the hyperplane. The quotient is a copy of \(R\) with an explicitly bounded minimum. A single exact shortest word on the output decodes to a shortest word on the input, including nonfree inputs. In every sufficiently large dyadic degree the output satisfies
\[
             \frac{\mu(X)}{g(X)}
                 \asymp_t H_L\left(\frac{H_0}{tn}\right)^{1/(t+1)},
             \qquad n^{1-o(1)}\le H_0\le n .
\]
Here \(H_0\) is a computable constant of a public model in that degree. The reduction can also use the flat model with \(H_0=1\). The shaped quotient retains a nearly linear normalized minimum on source families with \(H_L=n^{1-o(1)}\). This addresses the cost of locating a winning section. Optimization inside it can encode the entire original fixed-rank problem.

## Placewise shaping with a public coefficient

Use the public Fourier weight \(\alpha\) on \(R\), with certified squared minimum \(\mu_\alpha\) equal to the grade of one and \(H_0=\mu_\alpha/\operatorname{GM}(\alpha)\). The source-independent construction uses verified masks and has polynomial cost and height in \(n\). Its normalized shape is \(A_\sigma=\sigma\alpha/\operatorname{GM}(\alpha)\). Use a fixed deterministic rule to interpolate a rational totally real \(\omega\in K=\mathbb QR\) satisfying
\[
      2^{-1/t} A_\sigma^{-1/t}\le\sigma\omega\le 2^{1/t} A_\sigma^{-1/t}
\]
at all embeddings. Inverse Fourier interpolation, rational rounding and real symmetrization achieve this at polynomial precision. In particular \(1/2\le\operatorname{GM}(\omega)\le2\). One may use \(\alpha=\omega=1\) in a bounded degree. [Public Fourier model](CERTIFYING_A_RECIPROCAL_RATIO_ON_THE_SMALLER_PRIME_DUAL.md#a-public-model-for-the-unary-tests)

Clear a common grade denominator of \(L\). Write \(M\ge1\) for the grade of any nonzero basis vector in this normalization. Divide the original placewise Hermitian form by \(\sigma\omega\), in the same module chart. Compile the dual of this new form to a same-rank primal check and take the inverse transpose. This gives an explicit \(K\)-linear bijection \(T:L\to Y\), a split prime \(q\), and a scaled squared sandwich of prescribed relative accuracy between the modified source form and the coefficient metric of \(Y\). Here \(Y\subseteq(D^{-1})^t\) is the smaller prime dual, \(D=\bar Q\), with one polar direction \(c\). It contains \(R^t\) with index \(q\). Restoring \(\omega\) on the target compares \(q_\omega(Tv)\) to the **original** source form with the same distortion. Indeed the real extension of \(T\) commutes with placewise multiplication by \(\sqrt{\sigma\omega}\), and one may apply the original sandwich to those real vectors. The determinant scale of \(q_\omega\) on \(Y\) is \(\operatorname{GM}(\omega)q^{-2/N}\). Both the desired precision and an arbitrarily large polynomial lower bound on \(\log q\) can be supplied before sampling. [Inverse-transpose compilation and error bounds](A_RECOVERABLE_PRIME_COFACTOR_AT_EVERY_FIXED_RANK.md#compiling-the-dual-then-the-primal)

Set \(C_t=2^{t+12}\). After obtaining \(q\), let \(P\) be the largest dyadic power at most
\[
                     \left(H_0 q^{2/N}/(C_t N)\right)^{1/(2(t+1))}.
\]
The dyadic comparison uses integer powers and the exact field norm of \(\alpha\). Choose an integral real \(b\in R\) with
\[
                         |\sigma b-P\sqrt{\sigma\omega}|\le 4n
\]
at each embedding. For reproducibility use fixed rational midpoint approximations of the inverse Fourier coefficients for the half target, each with absolute error at most \(1/4\), round these approximations to integers, and add the conjugate of the resulting power-basis element. The starting precision can be fixed from the written heights and doubled with a certified interval error until the required absolute accuracy holds. Rounding a chosen rational midpoint is defined even at a tie. The same rule on \(n,t,q\) produces the identical \(b\). Polynomially many bits suffice since only absolute precision \(O(1/n)\) on the evaluation targets is needed before the inverse transform. This interpolation introduces no primeness or unit condition on \(b\).

The minimum and maximum of \(\sigma\omega\) have polynomial-bit bounds independent of \(q\). The compiler lower cutoff can therefore ensure \(P\sqrt{\min\sigma\omega}\) exceeds \(1000n(M+1)\), or any prescribed factor polynomial in the original numerical grade bound and \(n\). In particular \(\sigma b\ge2\) and \(|\sigma b|^2/(P^2\sigma\omega)\in[1/2,2]\). For exact input decoding take the compiler squared-distortion ratio at most \(1+1/(100(M+1))\) and increase the stated lower cutoff by an absolute constant if needed. This order of construction avoids a prime-size requirement depending on the bit height of an already chosen \(b\).

## The prime dual, its quotient, and the complete cap

Use the integral \((t+1)\)-by-\(t\) matrix \(F_b\) with column \(j\) equal to \(b e_j+e_{j+1}\). The lower \(t\) rows have determinant one. Its annihilating row is \(h=(1,-b,(-b)^2,\ldots,(-b)^t)\). Form the native dual \(X\) at the same prime with polar direction \(F_b(D)c\). The direction is nonzero because the lower minor stays invertible modulo \(q\). Written sizes and normal-form operations are polynomial in the original bits for fixed \(t\).

The map \(h:X\to R\) is surjective. At \(D\) it cancels the only possible pole, and the first ordinary coordinate of its row is one. Its kernel is exactly \(F_bY\). In fact the integral left inverse from the lower minor recovers the coefficient vector \(y\) of any \(x\) in this kernel. The vector \(y\) is integral off \(D\), has at most simple poles at \(D\), and its polar direction, when nonzero, is \(c\). Conversely \(F_bY\subset X\). The real quotient metric on the image is
\[
                     q_{1/D_b}(j),\qquad
                     D_b=\sum_{k=0}^t (b\bar b)^k .
\]
At each place this is the minimum energy of a realified lift of the reading \(j\), by orthogonal projection onto the adjoint row. All rational and integral lifts have at least that energy. Since \(|\sigma b|\ge2\),
\[
       \sigma D_b \le 2|\sigma b|^{2t}
                    \le 2^{t+2}P^{2t}/A_\sigma .
\]
Every nonzero quotient reading consequently costs at least \(2^{-t-2}P^{-2t}H_0\). The numerator of this lower bound is the actual minimum of the model on the integer ring in its normalized shape.

On the plane the singular values of \(F_b\) at \(\sigma\) lie between \(|\sigma b|-1\) and \(|\sigma b|+1\), by writing it as the sum of two coordinate isometries scaled by \(\sigma b\) and one. In particular \(q_0(F_b y)\le 5P^2 q_\omega(y)\). Hermite's inequality in dimension \(N\) gives \(\mu_\omega(Y)\le N\operatorname{GM}(\omega)q^{-2/N}\le2Nq^{-2/N}\). A public through-cap is therefore
\[
                       U=16NP^2 q^{-2/N}.
\]
It lies strictly below the lower bound for every nonzero quotient reading, by the definition of \(P,C_t\). The true minimum is at most \(10NP^2q^{-2/N}\). Thus the entire \(U\)-ball lies in the displayed kernel. Tests with the algebraic cap can use rational powers or outward rounding inside the strict margin. This argument pays for all omitted competitors without a supplied short word.

At the precision above the singular values compared to \(P\sqrt{\sigma\omega}\) are within \(1\pm (4n+1)/(P\sqrt{\min\sigma\omega})\). Compose with the compilation sandwich. Its final squared distortion ratio \(d\) can be bounded by a public rational from the input tolerances with \(d^2M<M+1\). Every source word of original grade above its minimum is then more expensive than every original minimizer after transport. Individual ties can split. The source shell maps precisely to the nonzero words of \(X\) through \(d\mu(X)\): outside the plane the public gap suffices, and inside it the original integer grade gap gives the claim. For a one-word oracle only the minimizer and the two inverse coordinate maps are needed.

Since the normalized minimum varies by at most the squared-distortion ratio when the metric is changed within a scaled sandwich, \(\mu(X)\asymp_t P^2 H_L q^{-2/N}\). The ambient scale is \(g(X)=q^{-2/((t+1)n)}\). Substituting \(P\) gives the stated formula. On arbitrary inputs at fixed rank the Fourier amplification reduction can first ensure \(H_L\ge n^{1-\varepsilon}\) with polynomial degree inflation for each fixed \(\varepsilon>0\); its canonical-filtration cost at higher rank is bounded-error quantum quasipolynomial. The combined reduction then reaches \(n^{1-\varepsilon-o(1)}\) with an explicit winning plane and preserves the strict quasipolynomial time target under this degree inflation. Achieving \(1-o(1)\) in the amplification exponent from every source uses the broader quasipolynomial dimension increase and does not preserve the same strict exponent by substitution. [Amplification costs and degree dependence](FOURIER_AMPLIFICATION.md)

## Using the row without its construction history

Regenerate \(b\) from the bare dimensions and the prime. Check \(h(D)c_X=0\) on the given polar direction and recover \(c\) using the lower minor. When this test succeeds, the kernel, quotient lower bound and upper cap proof above apply to that row without access to the compiler. The reduced problem is exact rank-\(t\) optimization on \(Y\) in the explicit Gram \(F_b^*F_b\). The hyperplane can already be supplied to an oracle; its discovery has polynomial cost on this class. For arbitrary source rank \(t\), the optimizer on this restricted class of rank-\((t+1)\) prime duals still suffices to solve the original problem. This is a reduction and a recognition result, with a physical gap certificate. It leaves unrestricted optimization on the reduced section open.

An exact quartic check uses \(t=2\), the model \(\alpha=3+\zeta+\bar\zeta\) and the rational shape \(\omega=1-(\zeta+\bar\zeta)/7\). A root has grade three, and a nonroot has grade at least \(2(3-\sqrt2)>3\). Thus \(H_0=3/\sqrt7\). For \(k=4294967600,\ q=k^8+1,\ a=k^2\bmod q\), the dyadic scale is \(128\); rounding the two real-basis coefficients gives \(b=127-9(\zeta+\bar\zeta)\). The native row is obtained from the smaller row \((1,k)\). The recovery uses the lower minor of \(F_b\), with independent exact enumeration in the original twelve-dimensional lattice. All eight minima agree with the section. Exact SVP in the projected quotient gives \(91954855/21668435277593979\), strictly above the public cap. [Exact shaped-frame replay](../../../code/research-audits/dyadic-single-row/check_shaped_winning_hyperplane.py)

The bidiagonal metric need not preserve an additional upper-field mark on the source. For a unary source restricted to two lower-field lanes, a different primitive ternary frame achieves the same shaped quotient gain while preserving every upper-root rotation exactly. [Upper-invariant ternary frame](A_PRIMITIVE_TERNARY_FRAME_PRESERVING_UPPER_ROOT_ROTATIONS.md)
