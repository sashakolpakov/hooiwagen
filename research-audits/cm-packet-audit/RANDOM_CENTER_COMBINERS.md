# Random centers in a Gaussian combiner

Let the primal lattice be \(L\), write \(\Lambda=L^\#\), and use probabilities proportional to \(\exp(-\pi\|x\|^2/s^2)\). Suppose a source supplies independent centered samples from \(D_{\Lambda,s}\). Two separate costs arise when using broad samples to produce or observe narrow ones. The following statements concern classical samples, or measurements with those laws. They place no restriction on an arbitrary coherent algorithm.

## Fractional scalars and the cost of integrality

Suppose \(\Lambda\) is an integral unimodular marked lattice of dimension \(D=rn\) over the dyadic cyclotomic ring \(R\) of degree \(n\). For nonzero field coefficients \(a_1,\dots,a_k\), the squared geometric-mean continuous width factor of \(\sum_i a_i X_i\) is
\[
v=\operatorname{GM}_{\sigma}\left(\sum_i|\sigma a_i|^2\right)
\ \ge\ \sum_i |N(a_i)|^{2/n}
\ \ge\ \sum_i (N J_i)^{-2/n},
\qquad J_i=\{b\in R:a_i b\in R\}.
\]
The first inequality is Jensen's inequality for log-sum-exp. The second uses the nonzero integral numerator ideal of each \(a_i\). Thus some \(J_i\) has norm at least \((k/v)^{n/2}\). Conditional on all other inputs, integrality of the sum confines \(X_i\) to one coset of \(J_i\Lambda\), or is impossible. This kernel follows locally by writing the module in a DVR basis. It has index \((N J_i)^r\).

For any integral ideal \(J\), the normalized lattice \((N J)^{-1/n} J\Lambda\) is stable. Indeed \(\Lambda\) is stable by integrality and determinant one. The lowest-slope term of an unstable ordinary canonical filtration would be invariant under the scalar marking, and hence span a field subspace \(V\). Localization gives \(J\Lambda\cap V=J(\Lambda\cap V)\), so on a field subspace of rank \(j\) the covolume scales by \((N J)^j\). After normalization no such term is destabilizing.

When \(k\ge2\) and \(v\le1\), put \(\gamma=(NJ_i)^{1/n}\ge\sqrt2\). At \(s/\sqrt2\ge 10(\log D+2)\), the Gaussian mass of any coset of \(J_i\Lambda\) is at most \(\tfrac32(s/\sqrt2)^D\). In fact its centered mass is largest by Poisson. Apply monotonicity from width \(s/\gamma\) to \(s/\sqrt2\) on the normalized stable lattice, then Poisson and reverse Minkowski on its stable dual. The parent mass is at least \(s^D\) by Poisson. Therefore the unconditional acceptance probability is at most \(\tfrac32\,2^{-D/2}\), uniformly in multiplier height. For a one-input exact isotropic contraction \(a\bar a=u/v'<1\) in lowest rational terms, \(J\bar J\subset v'R\) and \(NJ\ge(v')^{n/2}\ge 2^{n/2}\), giving the same bound. Fractional small-index scalars can produce an anisotropic change. A fixed succession of one-input scalars restoring isotropy pays the bound on its product. A union bound applies to a preassigned menu and a pool in which each tested combination uses independent leaves, with the number of tested candidate combinations accounted for. [Reverse Minkowski, Theorem 1.2](https://annals.math.princeton.edu/2024/199-1/p01)

## The Fourier law when every center is retained

For dyadic \(m\ge2\) let \(H\) be a Walsh matrix with \(HH^T=mI\) and first row all ones. Put \(Y=HX/m\) on \(m\) independent parents. The joint center \(c=Y\bmod\Lambda^m\) belongs to \(C=(H/m)\Lambda^m/\Lambda^m\). Given \(c\), the child coordinates are independent shifted Gaussians at width \(s/\sqrt m\). The probability of each joint center is proportional to the product of its child Gaussian normalizers, because the inverse transform preserves the energy up to the scalar \(m\).

Consequently averaging products of conditional polynomial or Hermite expectations over the actual centers cancels these normalizers. Poisson and orthogonality on \(C\) leave frequency tuples in
\[
 C^\perp=\{z\in L^m:H^Tz/m\in L^m\}.
\]
For every nonzero surviving tuple, \(\sum_j\|z_j\|^2=m\|H^Tz/m\|^2\ge m\mu(L)\), with \(\mu\) the squared minimum. Its Gaussian weight is at most \(e^{-\pi s^2\mu(L)}\), exactly the original parent attenuation. A polynomial in the child coordinates changes the Fourier prefactors. This exponent is a statement about the Gaussian factor, not a lower bound for every possible estimator. Weighting by a specified center character selects the corresponding coset of \(C^\perp\). Characters supported on the first coordinate label \(z\bmod mL\): orthogonality of two such characters is equivalent to inequivalence modulo \(mL\).

For one observed child and label, \(Y_1=(\sum_i X_i)/m\) already specifies its center \(c_1\). If \(\phi(w)=\mathbb E e^{2\pi i\langle w,X_1\rangle}\), every specified frequency \(r\in L/mL\) satisfies the exact identity
\[
 \mathbb E\left[e^{2\pi i\langle r,c_1\rangle} e^{2\pi i\langle w,Y_1\rangle}\right]
       =\phi((r+w)/m)^m .
\]
Here a lift of \(r\) is fixed on both sides. Derivatives provide the mixed polynomial readings. If the parent modulo \(2\Lambda\) has point probabilities at most \((1+\epsilon)2^{-D}\), finite Plancherel gives
\[
 \mathbb E_{r\text{ uniform}}|\phi(r/m)|^2
   =\Pr[X_1-X'_1\in m\Lambda]\le(1+\epsilon)2^{-D}.
\]
Hence a uniform frequency has absolute child correlation at least \(a>0\) with probability at most \((1+\epsilon)2^{-D}a^{-2/m}\). Parity flatness already holds above squared width \(C\log D\) on the dual of an integral lattice, by the integral shell count and Poisson. This inequality prices uniform labels. The metric could guide a different selection. [Integral shell and parity bounds](../../CENTERED_DUAL_SHELL_RECOVERY.md)

## Why the existing prefix estimator needs another operation

For independent observed children from separate batches, reduce \(mc_1\bmod m\Lambda\) further modulo two. This is a sum of independent parity vectors and is still pointwise bounded by \((1+\epsilon)2^{-D}\). With \(h\) fixed independent binary projections, the chance two observations match on them is at most \((1+\epsilon)2^{-h}\). The chance a pool of \(N\) independent labeled observations supplies even one such pair is at most \(\binom N2(1+\epsilon)2^{-h}\), also when the pair is selected after inspection. The chosen-center Fourier prefix estimator requires such correlated pairs as its subgroup shrinks. Independent random centers require exponentially many observations once \(h\) is linear in dimension. More general passive frequency-learning algorithms are outside this argument. [Chosen-center estimator](../../HOT_DUAL_FOURIER_SVP.md)

Completely pinning one center by sampling a constrained parent tuple has an exact orthogonal decomposition:
\[
 \{X\in\Lambda^m:\textstyle\sum_i X_i\in m\Lambda\}
 =\operatorname{diag}(\Lambda)\perp
   \{a\in\Lambda^m:\textstyle\sum_i a_i=0\}.
\]
Subtract the integral average to obtain the two summands. Pinning a translated center translates both summands. The diagonal component of the hot Gaussian on this constrained tuple is precisely the requested shifted child at width \(s/\sqrt m\), despite the small per-dimension index \(m^{1/m}\) of the entire kernel. The component sampler therefore still requires a construction. [Earlier coherent cooling analysis](../../TOTAL_COOLING_BOUND.md)

## Statistical queries on the center labels

There is also a bound for arbitrary bounded functions of the passive first-child label. In this experiment the decoder receives labels in a randomly scrambled ordinary coordinate system. Its queries may use previous answers. It has no Gram, scalar marking or lifted child coordinates as side information. Assume \(D\ge2\), \(m\ge2\) dyadic and \(\pi s^2/m\ge8\log(D+1)\). The primal is integral. Identify labels with the finite group \(G=\Lambda/m\Lambda\) by multiplying the first-child center by \(m\). Denote their actual law by \(\nu\). Its normalized-character expectations obey
\[
 \sum_{r\in L/mL}|\widehat\nu(r)|\le3.
\]
Indeed Poisson gives \(\phi(w)\le e^{-\pi s^2\operatorname{dist}(w,L)^2/2}\sum_{x\in L}e^{-\pi s^2\|x\|^2/2}\): split each summand into two factors and use centered maximality on the second. Write \(B=D+1\) and bound the number of vectors on integral grade \(j\) by \(B^{2j}\). The second factor is at most \((1-B^{2-4m})^{-1}\), whose \(m\)-th power is below two. Taking that power in the first factor assigns \(e^{-\pi(s^2/m)\|r_{\min}\|^2/2}\) to a shortest representative of each distinct residue. Their sum is at most \((1-B^{-2})^{-1}<3/2\).

Now draw \(U\) uniformly from \(\mathrm{SL}_D(\mathbb Z/m)\) and apply it to every label. This ordinary coordinate scrambling is attainable by integral unimodular changes of written basis. Every orbit on nonzero frequencies has size at least \(2^D-1\). A vector of exact order \(2^j\) is a primitive vector modulo \(2^j\) times \(m/2^j\); elementary determinant-one operations move between any two primitive vectors. For any prespecified \(|f|\le1\), Parseval with uniform group measure and the triangle inequality in \(L^2(U)\) give
\[
 \left(\mathbb E_U|\mathbb E_{U\nu}f-\mathbb E_{\rm unif}f|^2\right)^{1/2}
 \le\sum_{r\ne0}|\widehat\nu(r)|
       \left(\mathbb E_U|\widehat f(U^{-T}r)|^2\right)^{1/2}
 \le 3(2^D-1)^{-1/2}.
\]
For \(Q\) adaptive statistical queries with additive tolerance \(\delta\), follow the transcript obtained by returning the uniform expectations. By Markov and a union bound, all replies are valid on the scrambled true law except for a fraction at most \(9Q/((2^D-1)\delta^2)\) of scramblings, also after averaging internal random coins. Thus quasipolynomially many bounded label-only statistical queries at inverse-quasipolynomial tolerance have a common valid transcript with the uniform law on almost every scrambling. Raw dependent sample processing, Gram-guided functions and a coherent frequency transform require different analyses.

**A common public scalar marking.** For a free marked module of rank \(r\ge2\) one may retain the scalar action in the experiment, taking the coordinate scrambling uniformly in \(\mathrm{SL}_r(R/mR)\). This group lifts to integral module changes of basis by elementary matrices: \(R/mR\) is a local principal ideal ring, so a unimodular first column has a unit pivot and determinant-one row reduction applies. Its representation on character labels is the contragredient on the dual module; this is again a free rank-\(r\) representation with all elementary shears. Equivalently use trace duality and the principal different. In a suitable module basis the written matrix of the scalar action is identical for all these scramblings and both free graph models.

Put \(m=2^k\). The chain ring \(R/mR\) has residue field of order two and length \(nk\). If a frequency has ordinary additive order at least four, some coordinate has dyadic valuation \(v<n(k-1)\). Adding arbitrary multiples of that coordinate to another one gives at least \(2^{nk-v}>2^n\) elements of its orbit. Every order-two nonzero residue has all its representatives in \((m/2)L\). Its total contribution, summed over all order-two residues, is bounded by
\[
 2\sum_{0\ne x\in L}e^{-\pi(s^2/m)(m/2)^2\|x\|^2/2}
 \le \frac{2(D+1)^{2-m^2}}{1-(D+1)^{2-m^2}} .
\]
In the RMS bound above, use \(3\cdot2^{-n/2}\) for the order-at-least-four part and this last bound for the order-two part. For \(m^2\log(D+1)=\Omega(n)\) both contributions are exponentially small. This includes cooling from squared width of order \(n\) to order \(\log D\). The known module action can be used in the queries. The unknown scrambled metric, or additional information from the raw samples, is still outside the label-only model.

## A metric reading from the child

**Exact radial law from logarithmic squared width onward.** Let \(L_0,L_1\) be even unimodular lattices of the same dimension \(D\), let \(S=w^2\), and take \(64\log(D+1)\le S\le D^A\) for fixed \(A>0\). The laws of the exact squared length under \(D_{L_i,w}\) differ in total variation by
\[
 \exp[-\Omega(\min(D,S))].
\]
In the range \(S\le D/(8\pi)\), the bound is \(O(DS(D+1)^4e^{-2\pi S})\). Both estimates are uniform in the lattices. For \(S\ge cD\) the former gives \(e^{-\Omega_c(D)}\). At \(S=\Theta(\log D)\) the guarantee is polynomially small. Any processing of \(Q\) independent exact radial samples has distinguishing advantage at most \(Q\) times the one-sample total variation.

Write \(y=1/S\), \(B=D+1\) and \(\Theta_i(z)=\sum_{x\in L_i}e^{\pi iz\|x\|^2}\). Translation and Poisson inversion give the same weight-\(D/2\) transformation law on the full modular group for both lattices. Take \(z=x+iy\) to a standard fundamental domain point \(z'\) of height \(Y\ge\sqrt3/2\) and write \(\Delta=\Theta_0-\Theta_1\). Then
\[
 y^{D/2}|\Delta(z)|=(Y/S)^{D/4}|\Delta(z')|,\qquad Y\le S .
\]
The second inequality follows from \(Y=y/|az+b|^2\) with integers \(a,b\) and \(a\ne0\) for small \(y\). [Classical theta transformation law](https://www.epfl.ch/labs/tn/wp-content/uploads/2020/08/Lecture-Danylo-3.pdf#page=10)

For any integral lattice the grade-\(j\) count is at most \(2\binom{D+2j-2}{2j-1}\) for \(j\ge1\). Set \(r=e^{-\pi Y/2}<1/3\). Summing the binomial generating function at the odd indices and majorizing by all indices gives
\[
 \Theta_i(iY)\le 1+2r[(1-r)^{-D}-1]\le 2(3/2)^D .
\]
For \(Y\le S/16\) the normalized difference is thus at most \(4(3/4)^D\). This holds down to the minimal height of the fundamental domain. [Regev–Stephens-Davidowitz, integral shell bounds](https://doi.org/10.1016/j.jnt.2025.06.014)

For \(Y>S/16\), the coarser shell count \(B^{2j}\) gives \(|\Delta(z')|\le4 B^4 e^{-2\pi Y}\). The constant coefficients cancel, the least positive grade of an even lattice is at least two, and \(B^2 e^{-\pi Y}<1/2\) by the lower bound on \(S\). The normalized difference is at most \(4B^4 e^{-\pi S/8}\). If \(S\le D/(8\pi)\), the function \((Y/S)^{D/4}e^{-2\pi Y}\) is nondecreasing on \(0<Y\le S\), so one obtains \(4B^4e^{-2\pi S}\) instead. The small-height bound is then also at most \(4e^{-2\pi S}\).

Poisson gives \(y^{D/2}\Theta_i(iy)=\Theta_i(iS)\in[1,1+2B^4e^{-2\pi S}]\). Thus the normalized characteristic functions \(\Theta_i(x+iy)/\Theta_i(iy)\) have uniform difference at most a constant times these same bounds. Fourier inversion bounds each individual grade-probability difference. Beyond \(4DS\) the tail of either law is at most \(e^{-2\pi D}\Theta_i(iy/2)/\Theta_i(iy)\le 2^{D/2+1}e^{-2\pi D}\). Summing below the cutoff proves the sharpened bound. For the general bound, if \(S\le D\), then \(DS B^4\le B^6\le e^{6S/64}\), absorbing the prefactor in \(e^{-\pi S/8}\). For \(S>D\), \(DS B^4=D^{O_A(1)}\) is absorbed in \(e^{-\Omega(D)}\) for sufficiently large \(D\).

For the minimum-six and minimum-22 graphs, the first unequal grade is six, and the specialized bound records that larger exponent. [Radial precision for the two graphs](../../GRAPH_RADIAL_GAUSSIAN_PRECISION.md)

This applies to the first-child energy in the Walsh experiment. For an even unimodular parent at \(s^2\ge cD\), the law of the sum of two independent parents differs from \(D_{L,\sqrt2 s}\) by \(e^{-\Omega_c(D)}\) in total variation. In fact at any output \(z\in L\) the unnormalized mass is \(e^{-\pi\|z\|^2/(2s^2)}\rho_{s/\sqrt2}(L-z/2)\). By Poisson the last factor, divided by \((s/\sqrt2)^D\), is within \(\sum_{x\ne0}e^{-\pi s^2\|x\|^2/2}=e^{-\Omega_c(D)}\) of one, uniformly in the residue. Repeating along a binary tree costs at most \((m-1)e^{-\Omega_c(D)}\) by coupling, since subsequent widths increase. Thus \(q(mY_1)\) has exponentially close laws on the two models whenever \(m,s^2\) are polynomially bounded with \(s^2\ge cD\). Multiplying either exact reading by the common rational \(m^{-2}\) preserves this conclusion.

**Joint bounded queries.** In the ordinary scrambling experiment, allow each label to carry any side variable \(W\) whose law is unchanged by rewriting the basis. One example is the exact scalar \(W=q(Y_1)\). For any fixed \(|f|\le1\), let \(d(U)=\mathbb E f(Uc,W)-\mathbb E f(B,W)\) with \(B\) an independent uniform label. Then \(\mathbb E_U |d(U)|^2=O(2^{-D})\). Indeed the unconditional center law has density at most three relative to uniform from the Fourier sum above. Two independent centers therefore fail binary linear independence with probability \(O(2^{-D})\). Given any independent pair modulo two, ordinary random \(\mathrm{SL}_D(\mathbb Z/m)\), \(D\ge3\), sends it to a uniformly distributed pair independent modulo two: extend the two columns to determinant-one bases. The latter distribution differs from two unconstrained uniform labels by \(O(2^{-D})\) in total variation. The same transitivity and bound apply to one primitive column. Apply these facts to the first moment of \(\mathbb E f(Uc,W)\) and to its squared absolute value using two independent \((c,W)\) draws. The bounds hold conditionally on the sampled labels and their side variables on the respective good events, yielding the stated RMS estimate.

For exact energy readings the scalar laws themselves are exponentially close, so quasipolynomially many inverse-quasipolynomial-tolerance bounded queries have a common valid transcript on almost all ordinary scramblings of both models. The same conclusion for arbitrarily processed **independent radial observations alone** uses total variation directly and needs no scrambling or statistical-query restriction. Gram-guided choices of coordinate probes and the unreduced sample vectors contain additional information.
