# Point counts and exact shortest vectors in integral unimodular lattices

For a Euclidean lattice \(L\) of dimension \(D\), set \(\mu=\lambda_1(L)^2\) and
\[
 \Gamma(L)=\sup_{t\ge1}t^{-D}\#\{x\in L:0<\|x\|\le t\sqrt\mu\}.
\]
The radius in this supremum can grow arbitrarily with \(D\). The bound below holds for every positive definite integral unimodular lattice. In particular it applies to every canonical unitary ideal \(I\bar I=R\) with its coefficient metric in a power-of-two cyclotomic field.

**Theorem.** Uniformly in this class, \(\log_2\Gamma(L)\le .39514D+o(D)\). From a basis or integral Gram matrix, randomized exact SVP with success probability at least \(2/3\) takes time \(2^{.408467D+o(D)}\) and space \(2^{.259194D+o(D)}\), up to polynomial factors in the written input length. A common rescaling of the metric preserves the result.

Hhan, Kim, Kim and Laarhoven prove the unrestricted growth exponent \(\tfrac12\log_2(2e/\pi)=.3955994557\ldots\), classical time exponent \(.4085028\ldots\), and a faster quantum algorithm with exponent \(.2468965\ldots\). Our improvement concerns the classical algorithm on integral unimodular inputs. The last section gives a smaller intrinsic growth bound for the coefficient-norm split-prime benchmark and compares it with direct decoding when the coordinates are supplied. The quasipolynomial worst-case problem remains open. [Hhan–Kim–Kim–Laarhoven, Proposition 1.1 and Theorems 1.5, 1.7 and 11.1](https://opencryptology.org/2026/2761.pdf)

## Integer shells and the self-dual temperature

Use natural logarithms until converting to a running time. Write \(c=\mu/D\), \(z=1/(4\pi)\), and
\[
 F(s)=(1+s)\log(1+s)-s\log s,\qquad F(0)=0.
\]
Let \(A_k=\#\{x\in L:\|x\|^2=k\}\). On an occupied positive shell take one representative of each antipodal pair. For distinct representatives \(x,y\), both \(x-y\) and \(x+y\) are nonzero lattice vectors. Thus \(\langle x,y\rangle\) is an integer of absolute value at most \(k-\mu/2\). A polynomial vanishing at all these integers and normalized to one at \(k\) gives the identity matrix when applied entrywise to the Gram matrix of the representatives. A polynomial kernel of degree \(m\) has rank at most \(\binom{D+m}{m}\), since its rows lie in the evaluations of the degree-at-most-\(m\) polynomials in \(D\) coordinates. With \(v=k/D\) this proves
\[
 D^{-1}\log A_k\le F(2v-c)+o(1).                                      \tag{1}
\]
Here and below Stirling's error is uniform for \(k=O(D)\), including bounded \(k\). The factor two restoring signs is absorbed in the error. This is the usual polynomial method for spherical sets with a finite number of inner products. [Delsarte–Goethals–Seidel](https://doi.org/10.1007/BF03187604)

Write \(\Theta_L(y)=\sum_{x\in L}\exp(-\pi y\|x\|^2)\). Self-duality and Poisson summation give \(\Theta_L(y)=y^{-D/2}\Theta_L(1/y)\). Differentiation at \(y=1\) gives the exact balance
\[
 \sum_{x\in L}(\|x\|^2-zD)e^{-\pi\|x\|^2}=0.                          \tag{2}
\]
For \(k>zD+\sqrt D\) the weight \(k-zD\) is at least \(\sqrt D\). Consequently \(\Theta_L(1)\) is at most \(1+z\sqrt D\) times the Gaussian mass through \(zD+\sqrt D\). On this interval \(F(2v-c)-\pi v\) increases wherever \(\mu\le k\), because \(2F'(2v-c)>\pi\) for \(2v-c\le2z+o(1)\). Applying (1) to at most \(O(D)\) shells gives, uniformly for \(0<c\le .079578\),
\[
 D^{-1}\log\Theta_L(1)\le\max\{0,F(2z-c)-1/4\}+o(1).                 \tag{3}
\]
When there are no positive shells in the interval, the constant term alone suffices. For \(c\ge .079578>z\), (2) instead gives \(\Theta_L(1)\le c/(c-z)=O(1)\).

For every radius, \(\#(L\cap t\sqrt\mu\,B)\le e^{\pi\mu}\Theta_L(1/t^2)\le e^{\pi\mu}t^D\Theta_L(1)\). Therefore for \(c\le .060\), the growth exponent in nats is at most
\(\pi c+\max(0,F(2z-c)-1/4)\le .271566\). Both alternatives increase with \(c\) on that interval. For \(c\ge .079578\), the bound is \(\pi c+o(1)\le\pi/12+o(1)\). The last step uses the unimodular minimum bound \(\mu\le2\lfloor D/24\rfloor+2\), with the isolated exception \(D=23\), which has no asymptotic effect. [Rains–Sloane, Theorem 1](https://arxiv.org/abs/math/0207294)

## All but the small interval of radii

Set \(u=t^2\). For \(.060\le c\le .079578\) and \(u\ge (2\pi c)^{-1}\), apply a Gaussian majorant at \(y=(2\pi c u)^{-1}\). Poisson summation gives the uniform bound
\[
 {1\over D}\log{\#(L\cap\sqrt{u\mu}\,B)\over u^{D/2}}
 \le \tfrac12\log(2\pi e c)+D^{-1}\log\Theta_L(2\pi c u)
 \le .237+o(1)                                                       \tag{4}
\]
by (3) and \(2\pi c u\ge1\).

For \(1\le u\le(2\pi c)^{-1}\), summing (1) through \(u\mu\le D/(2\pi)\) gives
\[
 R_c(u)=F(c(2u-1))-\tfrac12\log u                                     \tag{5}
\]
as an upper bound up to \(o(1)\). On any subinterval its maximum occurs at an endpoint. In fact, writing \(w=c(2u-1)\), the sign of \(R_c'(u)\) is the sign of \(2(w+c)\log(1+1/w)-1\). This last expression increases with \(w\) because
\(\log(1+1/w)>(w+c)/(w(1+w))\). For \(w\le1/4\) use \(c\le w\) and \(\log(1+1/w)>2/(1+w)\), following by differentiation and \(\log5>8/5\). For \(1/4<w<1/\pi\) use \(c\le .08\) and \((1+.08/(1/4))/(1+1/4)<\log(1+\pi)\).

The upper endpoint \(F(1/\pi-c)+\tfrac12\log(2\pi c)\) increases with \(c\le .079578\). The value at a fixed lower endpoint also increases with \(c\). For \(.060\le c\le .075\), taking the lower endpoint \(1\) costs at most \(.272015+o(1)\) nats. For \(.075\le c\le .079578\), taking lower endpoint \(1.15\) costs at most \(.273510+o(1)\) nats. Each is below \(.39514\log2\).

## Integral inner products near the first shell

It remains to treat \(.075\le c\le .079578\), \(1\le u\le1.15\). We first consider a single shell \(k=u\mu\) with \(v=k/D=cu\). Normalize its representatives to unit length and write
\[
 \tau=1-\frac1{2u},\quad r=\tau-.056,\quad
 \rho=\operatorname{arcosh}\frac{2-r^2-\tau^2}{\tau^2-r^2}.
\]
Every off-diagonal inner product \(a\) belongs to \([-\,\tau,\tau]\cap k^{-1}\mathbb Z\). For a fixed row \(x\) and fixed \(|a|>r\), orient the relevant representatives so that \(x\cdot y=|a|\). Any two oriented representatives still belong to distinct antipodal pairs. Their normalized projections \((y-|a|x)/\sqrt{1-a^2}\) have pairwise inner products at most \(s=(\tau-a^2)/(1-a^2)\). The number of entries of this absolute value per row is therefore at most \(\exp(DK(s)+o(D))\), where the classical spherical-code bound gives
\[
 K(s)=F\big((1/\sqrt{1-s^2}-1)/2\big).
\]
The error is uniform for the compact range of \(s\) here, by monotonicity, continuity of \(K\), and a fixed mesh followed by a limit. Only this latitude estimate uses the spherical-code theorem. The stronger 2026 unrestricted kissing estimate has already been accounted for in the published general algorithm. [Kabatianskii–Levenshtein formula, Chapter 2 §1.2](https://cdn.openai.com/pdf/ten-proofs-oai.pdf)

Form the polynomial \(P(a)=\prod_{j=-\lfloor rk\rfloor}^{\lfloor rk\rfloor}(a-j/k)/(1-j/k)\). It has \(P(1)=1\). On a surviving inner product write \(a\) for its absolute value. Then
\[
 \log|P(a)|\le -kG(a,r)+O(\log D),\quad
 G(a,r)=\int_{-r}^{r}\log\frac{1-x}{a-x}\,dx .
\]
This estimate holds even at the first surviving grid point. With \(m=\lfloor rk\rfloor\), the absolute product is
\((ka+m)!(k-m-1)!/[(ka-m-1)!(k+m)!]\). Uniform Stirling bounds with \(0!=1\) give the displayed error, interpreting \(0\log0=0\).

Set
\[
 E=\max\{0,\sup_{r\le a\le\tau}[K((\tau-a^2)/(1-a^2))-2vG(a,r)]\},
 \qquad j=\lceil DE/(2\rho)\rceil .
\]
Multiply \(P(a)\) by
\[
 {T_j((2a^2-r^2-\tau^2)/(\tau^2-r^2))\over
  T_j((2-r^2-\tau^2)/(\tau^2-r^2))}.
\]
This factor equals one at \(1\) and has absolute value at most \(2e^{-j\rho}\) for all \(r\le |a|\le\tau\), by the defining cosine and hyperbolic-cosine formulas for the Chebyshev polynomials. The sum of squares of all off-diagonal entries in any row of the resulting matrix is \(\exp(o(D))\) or smaller. This follows by summing the individual latitude estimates over \(O(D)\) possible integer inner products. The diagonal is one. For a real symmetric matrix \(M\), \((\operatorname{tr}M)^2\le\operatorname{rank}(M)\|M\|_F^2\). The polynomial rank bound therefore gives
\[
 {1\over D}\log(A_k/u^{D/2})
 \le F(2rv+E/\rho)-\tfrac12\log u+o(1).                              \tag{6}
\]

The interval certificate uses \(c=.079578\) throughout. For each \(a\) the expression inside \(F\) is the maximum of \(2rv\) and \(2rv+[K(s)-2vG(a,r)]/\rho\). Both increase with \(v\). Indeed \(G(a,r)\le G(r,r)<r_{\min}\rho_{\min}\) on this rectangle, as checked in the certificate. Write \(a=r+.056\,w\), \(0\le w\le1\). On a box in \((u,w)\), \(\tau,r,v\) increase with \(u\), \(\rho\) decreases, \(s\) increases with \(\tau\) and decreases with \(a\), and \(G\) decreases with \(a\) and increases with \(r\) for \(a>r\). The last two facts follow directly from the integral. These monotonicities give an outward upper bound on (6) for every point of each box, including the supremum over \(a\) since \(F\) increases. The binary subdivisions cover the entire initial rectangle. The checker certified 8,463 leaves with maximum upper endpoint below \(.395139993\) bits per dimension. A ball in this range contains at most \(O(D)\) integer grades, and each lower grade has a weakly smaller divisor \((k/\mu)^{D/2}\). This proves the asserted whole-ball bound. [Exact latitude certificate](../../experiments/unimodular_growth_latitudes.py)

## Algorithm and written input

The minimum-time endpoint of the Hhan–Kim–Kim–Laarhoven tradeoff for an admissible point-count bound \(b\) has classical time and space exponents
\[
 T(b)=-\tfrac12\log_2(1-2^{2b-2}),\qquad S(b)=\tfrac12\log_2(1+2^{2b-2}).
\]
This is their Theorem 1.5 at \(\alpha=S(b)\), in the range \(\frac12\log_2(4/3)\le b\le1/2\). At \(b=.39514\), these are \(.40846641297\) and \(.25919330037\) rounded upward. Their implementation uses polynomially many bits of precision and absorbs polynomial input-length overhead. The proof uses the actual known uniform growth bound as an algorithm parameter, so the solver never has to estimate \(c\) or compute any theta coefficient. The \(.2468965\ldots\) quantum bound in the same paper uses additional projected-list geometry. Substitution into the classical endpoint proves only the classical rates above. [Theorem 1.5 and §2, including the precision convention](https://opencryptology.org/2026/2761.pdf)

A rational Gram matrix of an integral form can be used directly for inner products. An alternative is to factor it as \(B^\top B\) and approximate \(B\) by a nonsingular rational matrix \(\widetilde B\). In the integral unimodular normalization the lattice energies are integers and \(\mu=O(D)\). Choose relative norm distortion \(1\pm D^{-3}/100\). This requires only polynomially many bits in the Gram encoding, by the determinant and adjugate bounds for its least eigenvalue and standard rational approximations to Cholesky square roots. The gap to the next distinct original energy exceeds the resulting possible error at the minimum. Every shortest word in the approximation therefore lifts to an exact original minimum; the integer coordinates can be checked in the original Gram. The normalized counting parameter for \(\widetilde B\) grows by at most \(((1+\epsilon)/(1-\epsilon))^D\), since both the radius and the minimum distort by these relative factors. This contributes \(o(D)\) in the exponent. Any common rescaling cancels from normalized counts and this gap comparison. The same argument applies to the integral coefficient-cube corollary below, whose minimum also satisfies \(O(D)\). For bounded exceptional dimensions ordinary exact SVP suffices.

## Native split primes and other sublattices of the coefficient cube

Let \(L\subseteq\mathbb Z^D\) in the ordinary coefficient metric and \([\mathbb Z^D:L]\le 2^{(1/4+o(1))D}\). Then
\[
 \log_2\Gamma(L)\le .367721D+o(D),\qquad
 T<2^{.388261D+o(D)},\qquad S<2^{.251027D+o(D)}.
\]
This includes every native kernel \(f(\omega)=0\bmod p\) in degree \(D\) with \(p=2^{(1/4+o(1))D}\), regardless of the chosen split prime, root or basis. The index is exactly \(p\), since constants map onto \(\mathbb F_p\). The proof needs the existence of the ambient isometric coefficient cube. After passing to \(G\), the algorithm itself only uses the counting parameter.

Take all ternary words of weight \(\lfloor aD\rfloor\), where \(a=.03433137\). There are \(2^{(H_2(a)+a)D+o(D)}\) such words and \(H_2(a)+a>1/4\), with \(H_2\) the binary entropy in bits. One quotient class contains \(M=\exp(\Omega(D))\) of them. For any Euclidean vectors \(w_i\),
\(\sum_{i,j}\|w_i-w_j\|^2=2M\sum_i\|w_i\|^2-2\|\sum_iw_i\|^2\).
The average over distinct pairs in the chosen class is at most \(2aDM/(M-1)\). Some nonzero difference belongs to \(L\), so \(c\le c_*=2a+o(1)\). This is a proof of a radius guarantee. The algorithm does not enumerate this ternary set.

Integrality still gives (5) throughout \(1\le u\le(2\pi c)^{-1}\), with maximum at one of the two endpoints. Even if \(c\to0\), the largest shell considered has \(k\le D/(2\pi)\), so the sum over grades is polynomial and all errors are uniform. At larger \(u\) use the ambient cube and Poisson summation for \(\mathbb Z^D\) in (4). The upper exponent in nats becomes \(\tfrac12\log(2\pi e c)+\log \Theta_{\mathbb Z}(1)\). Here \(\Theta_{\mathbb Z}(1)\le1+2e^{-\pi}/(1-e^{-3\pi})\). All three endpoint bounds increase with \(c\le c_*\), and evaluating at \(2a\) gives an upper bound below \(.367721\log2\), absorbed with the uniform \(o(1)\) error. This proves the corollary by the same classical algorithm.

If the coefficient embedding \(L\subset\mathbb Z^D\) is given, one already has a faster direct classical search. Form the Smith quotient of order \(H=[\mathbb Z^D:L]\). In coordinate order, keep the minimum accumulated squared cost of a prefix in each quotient class, with a flag for a nonzero prefix and a predecessor for reconstruction. A ball of squared radius \(O(D)\) allows only \(O(\sqrt D)\) choices per coordinate. The quotient updates therefore cost \(H\,\mathrm{poly}(D,S)\) time and storage, where \(S\) here denotes the input bit length. At the benchmark density this is \(2^{D/4+o(D)}\mathrm{poly}(S)\). The growth argument above applies even when the algorithm receives only a Gram matrix and the ambient cube is unspecified. Arbitrary indices, arbitrary invariant metrics and an improved quantum exponent remain outside this corollary.

The reproducible command from the repository root is `python3 research-audits/dyadic-single-row/integral_unimodular_growth.py`, with Python 3 and `python-flint`. It checks every scalar estimate in Arb ball arithmetic and runs the independent full rectangle certificate. The code verifies deterministic mathematical constants rather than executing the exponential SVP algorithm. [Combined verifier](../../../code/research-audits/dyadic-single-row/integral_unimodular_growth.py)
