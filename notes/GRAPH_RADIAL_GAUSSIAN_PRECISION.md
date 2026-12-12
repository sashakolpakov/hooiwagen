# Exact radial precision for the norm-six and norm-22 graph lattices

Let \(L_+\) and \(L_-\) be the high-distance even unimodular graph lattices of the same ordinary dimension \(D=2n\), with squared minima six and 22, respectively. The positive instance has \(2D\) vectors of squared length six. For \(S>0\), let \(P_\pm\) be the laws of the **exact squared length** \(q(x)\) of an ordinary sample from \(L_\pm\) with mass proportional to \(\exp(-\pi q(x)/S)\). Thus \(S\) is the squared sampling width. The results use only the stated shell, parity and unimodularity hypotheses. [Graph construction and minima](INDECOMPOSABLE_NORM_SIX_NEIGHBORS.md) · [Uniform upper bound for general lattice pairs](research-audits/cm-packet-audit/RANDOM_CENTER_COMBINERS.md#a-metric-reading-from-the-child)

**Theorem.** For all sufficiently large \(D\), uniformly for \(16\log(D+1)\le S\le D/(128\pi)\),
\[
 d_{\rm TV}(P_+,P_-)\asymp
       D e^{-6\pi S}\min\{1,S/\sqrt D\}.                            \tag{1}
\]
Here \(\log\) is natural and the comparison constants are absolute. In the same range the difference of the two expected energies, in the order negative minus positive, is \((12+o(1))D S^2e^{-6\pi S}\), with uniform relative error. Thus independent energy observations can distinguish the models with polynomially many samples when \(S=C\log D\) for a fixed admissible \(C\). At linear squared width their advantage from quasipolynomially many independent observations is exponentially small. These are bounds on observations after sampling. Access to Gaussian samples at logarithmic squared width from an arbitrary hidden Gram remains an additional computational assumption. [Centered-sample reduction](CENTERED_DUAL_SHELL_RECOVERY.md)

## The mean and a direct bounded observation

Write \(\theta_L(z)=\sum_{x\in L}\exp(\pi izq(x))\), \(k=D/2\), \(A=6\pi S\). All energy grades are even. For integer \(j\ge1\) the number \(a_j\) of vectors of squared length \(j\) is at most
\(\binom{D+2j}{2j}\le(D+1)^{2j}\). Indeed the cardinal polynomials \(\prod_{l=-j}^{j-1}(\langle v,x\rangle-l)\), indexed by the vectors \(v\) on that shell, are linearly independent on it by evaluation. At height \(S\) the contribution of grades \(j\ge8\) to the theta series and its first derivative is \(O((D+1)^{16}e^{-8\pi S})\). This follows by summing the geometric majorant and its first derivative. The first nonconstant term of the positive series is \(2D e^{-6\pi S}\); the negative series has no such term. The cold mean energy difference is therefore \((12+o(1))D e^{-6\pi S}\). [Integral shell count](CENTERED_DUAL_SHELL_RECOVERY.md#integer-probes-from-the-same-sampler)

Poisson summation gives \(\theta_L(i/S)=S^{D/2}\theta_L(iS)\). Logarithmic differentiation gives the exact mean for squared width \(S\),
\[
 {\mathbb E}_{S,L}q=\frac{DS}{2\pi}-S^2{\mathbb E}_{1/S,L}q .
\]
The cold-shell computation proves the asserted signed mean difference. To use a bounded observation, put \(H=4DS\). For each lattice the centered Gaussian mass ratio at squared widths \(2S,S\) is at most \(2^{D/2}\) by Poisson and monotonicity. Thus \(\Pr(q>u)\le2^{D/2}\exp(-\pi u/(2S))\). The error from replacing \(q/H\) by \(\min(q/H,1)\) in either mean is at most \(2^{D/2}e^{-2\pi D}/(2\pi D)\), by integration. This already gives the lower bound \(\Omega(S e^{-6\pi S})\). In conjunction with the elementary upper bound below it gives the exponential rate \(-\log d_{\rm TV}/S\to6\pi\) whenever \(\log D\ll S\ll D\).

## The principal arc and the other modular images

The characteristic function in the period-one coordinate \(x\) is \(\chi_L(x)=\theta_L(x+i/S)/\theta_L(i/S)\). Its Fourier coefficients are the probabilities of the integer grades \(q/2\). In the standard modular domain write \(Y=\operatorname{Im}(\gamma(x+i/S))\ge\sqrt3/2\). The modular weight \(k\) gives
\[
 S^{-k}|\theta_L(x+i/S)|=(Y/S)^{D/4}|\theta_L(\gamma(x+i/S))|.
\]
Here \(Y=(1/S)/|c(x+i/S)+d|^2\le S\); a reducing matrix has \(c\ne0\) for \(S\) large. The transformation is a consequence of evenness and unimodular Poisson summation. The bound \(|\theta_L(x'+iY)|\le(1-e^{-\pi Y/2})^{-D-1}\) follows by the binomial shell count and summing over all nonnegative polynomial degrees. [Classical theta modularity, §2](https://www.its.caltech.edu/~matilde/Zagier123ModularForms.pdf#page=33)

For \(\sqrt3/2\le Y\le2\) this gives \(O((2/S)^{D/4}1.35^{D+1})\). For \(2\le Y\le S/2\) it gives at most \(2^{-D/4}(1-e^{-\pi})^{-D-1}\). Both bounds are \(O(e^{-D/10})\) for sufficiently large \(D\) in the theorem's range. If \(Y>S/2\), then \(|c|=1\) and \(x\) is within \(1/S\) of an integer. Thus on \([-1/2,1/2]\) outside \(|x|\le1/S\) the normalized characteristic functions themselves have size \(O(e^{-D/10})\).

On \(|x|\le1/S\), put \(v=Sx\). Ordinary inversion gives exactly
\[
 \chi_L(x)=(1-iv)^{-k}
       \frac{\theta_L(iS/(1-iv))}{\theta_L(iS)} .
\]
The transformed height is \(Y=S/(1+v^2)\in[S/2,S]\). The geometric bound for all grades \(j\ge8\) is \(O((D+1)^{16}e^{-8\pi Y})\). After multiplication by \((Y/S)^{D/4}\) this is at most \(O((D+1)^{16}e^{-8\pi S})\), since \(Y^{D/4}e^{-8\pi Y}\) increases through \(Y=S\) in the stated range. The same inequality holds with \(6\pi\) in place of \(8\pi\). Expanding the two denominators around one therefore gives
\[
 \chi_+(x)-\chi_-(x)=2D e^{-A}\{E_A(Sx)-E_0(Sx)\}+O(\varepsilon),
 \quad
 E_\lambda(v)=(1-iv)^{-k}
     \exp[-\lambda((1-iv)^{-1}-1)],                                \tag{2}
\]
where \(\varepsilon=(D+1)^{16}e^{-8\pi S}+D^2e^{-2A}+e^{-D/10}\).
For example the product of the denominator correction and the grade-six numerator is \(O(D^2e^{-2A})\) after the height bound. Replacing the right side's packets by their periodizations \(\sum_{\ell\in\mathbf Z}E_\lambda(S(x+\ell))\) makes (2) valid for every \(x\). Indeed terms with \(\ell\ne0\) on the fundamental interval decay as \(e^{A}(1+S^2(|\ell|-1/2)^2)^{-k/2}\). On \(1/S<|x|\le1/2\), the central term after multiplication by \(e^{-A}\) is at most \(2^{-k/2}\). All these errors are absorbed in \(\varepsilon\).

Dropping the packet cancellation already bounds \(\sup_x|\chi_+-\chi_-|=O(D e^{-A})\), since \(|E_\lambda(v)|\le1\) for \(0\le\lambda\le A<k/8\). Fourier inversion bounds each grade separately. Truncating at \(q\le H\) and using the preceding tail bound gives the elementary estimate \(d_{\rm TV}=O(D^2S e^{-A})\).

## The matching factor

For the lower bound in (1), take \(v=1/[4\max(\sqrt k,A)]\) in (2). The magnitude \(|E_0(v)|\) is bounded below by an absolute constant. In \(E_A(v)/E_0(v)\), the real part of the exponent is nonnegative and its imaginary part is \(-Av/(1+v^2)\). The magnitude of its sine is bounded below by a constant times \(\min(1,A/\sqrt k)\). The remainder in (2) is \(o(D e^{-A}\min(1,A/\sqrt k))\) uniformly, by the two explicit bounds on \(S\). The difference of two expectations of a unit-modulus test is at most \(2d_{\rm TV}\), giving the lower bound. This observation also gives an explicit decision rule. At this single \(x=v/S\), the negative model has expectation \(E_0(v)+O(\varepsilon)\), whereas the positive model is separated from that known number by at least a constant times the right side of (1). Hoeffding's inequality on the real and imaginary parts gives constant-error decision using \(O(D^{-2}e^{12\pi S}\max(1,D/S^2))\) independent radial samples, for sufficiently large \(D\). The membership promise is precisely the two graph models.

For the upper bound, let \(\mathcal P f(x)=\sum_{\ell} f(S(x+\ell))\), and write \(\|\widehat g\|_1=\sum_{j\in\mathbf Z}|\widehat g(j)|\) for a period-one function. For any \(\sigma\ge1\) and \(\xi\in\mathbf R\), Fourier Cauchy–Schwarz and Parseval give
\[
 \|\widehat g\|_1\le C\sqrt\sigma\left(\|g\|_2+
                   \sigma^{-1}\|(\partial_x-i\xi)g\|_2\right).
\]
Indeed \(\sum_j(1+(2\pi j-\xi)^2/\sigma^2)^{-1}\le C\sigma\).

Apply this inequality with \(\sigma=S\sqrt k\), \(\xi=S(k-\lambda)\), \(0\le\lambda\le A\). On \(|v|\le1\) one has
\[
 |E_\lambda(v)|\le e^{-kv^2/8},\qquad
 |(\partial_v-i(k-\lambda))E_\lambda(v)|\le 4k|v|e^{-kv^2/8}.
\]
The first follows from \(\log(1+v^2)\ge v^2/2\) and \(\lambda\le k/8\). The second follows by logarithmically differentiating, which gives \(ik/(1-iv)-i\lambda/(1-iv)^2\). If \(h(v)=(1-iv)^{-1}-1\), then \(|h(v)|\le|v|\), \(|h'(v)|\le1\). Integration in \(x=v/S\) gives
\[
 \|\mathcal P E_\lambda\|_2=O(\sigma^{-1/2}),\quad
 \|(\partial_x-i\xi)\mathcal P E_\lambda\|_2=O(\sigma^{1/2}).
\]
For \(\mathcal P(h E_\lambda)\) the corresponding estimates are smaller by a factor \(k^{-1/2}\), including the derivative of \(h\), since \(\int |v|^{2j}e^{-kv^2/4}dv=O_j(k^{-j-1/2})\). In these estimates the region \(|v|>1\) and all noncentral periodized copies are negligible. Explicitly their unperiodized absolute values are bounded by \(e^{k/8}(1+v^2)^{-k/2}\) for both functions, and \(O(k)\) times this for their centered \(v\)-derivatives. On \(1<|v|\le S/2\) their squared integrals are exponentially small in \(k\) by factoring out \(2^{-k/2}\) from \((1+v^2)^{-k}\). On the other copies use \(|v|\ge S(|\ell|-1/2)\) and sum the sup bounds, including the derivative factor \(S\). Here \(S=O(k)\).

It follows that \(\|\widehat{\mathcal P E_\lambda}\|_1=O(1)\) and \(\|\widehat{\mathcal P(hE_\lambda)}\|_1=O(k^{-1/2})\). Since \(\partial_\lambda E_\lambda=-hE_\lambda\), integration in \(\lambda\) and the triangle inequality also give
\[
 \|\widehat{\mathcal P E_A}-\widehat{\mathcal P E_0}\|_1
       =O(\min(1,A/\sqrt k)).
\]
There are \(O(DS)\) grades through \(H\); the uniform remainder in (2) contributes \(O(DS\varepsilon)\) to the sum of absolute Fourier coefficient differences through this cutoff. The discarded true radial tails have mass at most \(2^{D/2+1}e^{-2\pi D}\). Both contributions are \(o(D e^{-A}\min(1,A/\sqrt k))\) uniformly. This proves (1).

A sampler returning only a radial observation at broad width can be simulated to exponentially small total variation on any even unimodular input of the same dimension by using \((E_8)^{D/8}\) and sampling its fixed-dimensional summands. The general radial indistinguishability theorem supplies this consequence. Such a simulator at linear width does not supply the logarithmic-width observations used to recover the first shell. [General radial theorem and width dependence](research-audits/cm-packet-audit/RANDOM_CENTER_COMBINERS.md#a-metric-reading-from-the-child)
