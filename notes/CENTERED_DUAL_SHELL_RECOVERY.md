# Recovering an integral lattice ball from centered dual Gaussian samples

Let \(L\) have positive definite **integral pairing**, ordinary dimension \(D\), and written Gram \(G\). Write \(q(x)=\langle x,x\rangle\). A classical randomized reduction returns every \(x\in L\) with \(q(x)\le b\), for any positive integer \(b\), from independent samples at a **single width and center** on \(L^\#\). The bound with local interpolation is \([2(D+1)(b+1)]^{O(b+1)}\operatorname{poly}(\text{written bits})\), at squared width \(200\lceil\log_2(16(D+1)(b+1))\rceil\). In particular \(b=O(\log D)\) gives \(\exp(O(\log^2D))\) work apart from the cost of generating each sample. The direct single-value proof below first gives
\[
 [2(D+1)(b+1)]^{O((b+1)^2)}\operatorname{poly}(\text{written bits})
\]
work including the number of sample calls, with success probability at least \(2/3\). Here a call draws \(Y\in L^\#\), in dual basis coordinates, with weight \(\exp(-\pi q(Y)/s^2)\) at zero. Put \(H=16(D+1)(b+1)\) and take the integer squared width \(s^2=100(b+1)\lceil\log_2 H\rceil\). Inverse-polynomial total variation per draw suffices at fixed \(b\), with the polynomial depending on \(b\). Generally inverse to a sufficiently large multiple of the total call budget suffices, also for conditional variation bounds given previous outputs.

At fixed cap this costs polynomial time **given the samples**. At polylogarithmic cap the reduction costs quasipolynomial time. It applies to nonorthogonal shells, nonfree modules and unmarked integral lattices. The input Gram can be arbitrarily ill-conditioned. The centered sampler and its specified accuracy are computational hypotheses. For the marked free even binary targets of the fixed-cutoff reduction, cap six suffices. [Fixed-cutoff reduction](BOUNDED_MINIMUM_FREE_EVEN_DECISION.md) · [Earlier shifted-sample reduction](HOT_DUAL_FOURIER_SVP.md) · [Frame case via degree-four moments](research-audits/cm-packet-audit/CENTERED_GAUSSIAN_FRAME.md)

## Integer probes from the same sampler

Let \(a_t=\#\{x:q(x)=t\}\), \(t\ge1\), and \(A=(D+1)^2\). On the shell \(q(x)=t\), each point \(v\) has cardinal polynomial
\[
 \delta_v(x)=\prod_{\ell=-t}^{t-1}\frac{\langle v,x\rangle-\ell}{t-\ell}.
\]
The pairings are integers, and equality in Cauchy–Schwarz at \(+t\) forces \(x=v\). These polynomials interpolate all functions on the shell. Counting monomials gives \(a_t\le(D+1)^{2t}=A^t\). [Prior shell bound](research-audits/sparse-prime-charts/THETA_DECISION_EVALUATION_AUDIT.md)

Write \(u=\exp(-\pi s^2)\). By Poisson summation on \(2L^\#\), the Gaussian probability of each residue modulo \(2L^\#\) is between \(2^{-D}(1-\epsilon)/(1+\epsilon)\) and \(2^{-D}(1+\epsilon)\), with \(\epsilon=\sum_{t\ge1}a_t u^{t/4}<1/100\). Indeed the dual coset sum has constant term one and nonconstant terms bounded in absolute sum by \(\epsilon\), and the corresponding centered normalizing sum for \(L^\#\) lies in \([1,1+\epsilon]\). In \(4D+16\) draws the chance of missing full rank modulo two is at most \(2^D(0.51)^{4D+16}\), by testing all nonzero binary functionals in the proof. Also
\[
 \mathbb E\exp\!\left(\frac{\pi q(Y)}{2s^2}\right)
 =\rho_{\sqrt2s}(L^\#)/\rho_s(L^\#)\le 2^{D/2}
\]
by centered Poisson summation. With probability greater than \(0.99\) we obtain \(D\) independent probes \(w_1,\dots,w_D\in L^\#\) of lengths at most \(R=H^4\). For example discard the batch if any draw exceeds \(2s\sqrt{D+4}\), or if its residues fail to span. The preceding tail inequality and elementary binary linear algebra price this step. Every reading \(h_i(x)=\langle w_i,x\rangle\) is integral. The vector of all readings determines \(x\) by an exact rational linear system, regardless of the conditioning of that system. Use fresh independent samples for estimation.

## Estimating the coefficients of a normalized power series

For each multi-index of positive degree \(k\le h=4b+1\), denote the corresponding product of readings by \(P(x)\). Consider
\[
 M_P(z)=\sum_{x\in L}P(x)z^{q(x)},\qquad
 Z(z)=\sum_{x\in L}z^{q(x)},\qquad F_P(z)=M_P(z)/Z(z).
\]
Both numerator and denominator have integer coefficients and \(Z(0)=1\). Thus the formal coefficients of the quotient are integers too. This permits exact recovery from approximate data at the single real argument \(u\).

For clarity take derivatives in the physical Euclidean space, and put \(Y'=\sqrt{2\pi}Y/s\). By completing the square and Poisson summation,
\[
 \mathbb E\exp(\langle v,Y'\rangle-\|v\|^2/2)
 =\frac{\sum_{x\in L}u^{q(x)}
             \exp(i\sqrt{2\pi}\,s\langle v,x\rangle)}{Z(u)} .
\]
The symmetric lattice makes either Fourier sign equivalent. Differentiate at zero in the \(k\) probe directions indexing \(P\), with repetitions as required. On the left this gives a product of linear readings with its Gaussian contraction terms subtracted (the multivariate Hermite polynomial). On the right it gives \((i\sqrt{2\pi}s)^k F_P(u)\). Odd degrees vanish. Even derivatives are real, with sign \((-1)^{k/2}\). All contractions use only pairings of probes and samples computed using the inverse Gram. [Poisson summation for weighted lattice theta functions](https://people.math.harvard.edu/~elkies/M272.19/oct16.pdf)

Each projection of \(Y'\) has subgaussian moment generating function bounded by \(\exp(\|v\|^2/2)\), from the same identity. The Wick formula sums over partial pairings of \(k\) indices. Each pair contributes a probe inner product and each singleton a linear reading of \(Y'\). Hölder's inequality and the subgaussian moment bound give \(L^2\) norm at most \((C(k+1)^2 R)^k\) for the whole estimator, for an absolute \(C\), including its normalization since \(\sqrt{2\pi}s>1\). Median-of-means therefore estimates each \(F_P(u)\) to absolute error \(u^b/32\) in \(H^{O((b+1)^2)}\) samples. The number of products is at most \((D+1)^h\). A logarithmic confidence factor gives simultaneous success, using the same draws for every product.

On the complex circle \(|z|=1/(4A)\), one has \(|Z(z)-1|\le1/3\) and \(|M_P(z)|\le 3h! R^h\), since \(t^{k/2}\le h!e^t\) for \(t\ge1\). Cauchy's bound gives \(|[z^j]F_P|\le 5h! R^h(4A)^j\). For each \(0\le j\le b\), after subtracting the exactly recovered lower coefficients and dividing by \(u^j\), the later terms have absolute sum at most
\[
 10h!R^h(4A)^{b+1}u<1/16.
\]
The chosen width has ample slack for this inequality, since \(R=H^4\), \(h\le4(b+1)\) and \(4A\le H^2\). The estimation error contributes at most \(1/32\). Nearest-integer rounding recovers every quotient coefficient through grade \(b\). One can approximate \(u,\pi\) and all Hermite scaling constants by ordinary interval arithmetic. For the extraction, recomputing the residual from the original estimate at each grade needs \(O(b\log(1/u)+\log(h!R^h(4A)^{b+1})+\log(b+2))\) fractional bits with a fixed guard factor. This handles cancellation from earlier grades. Sample-coordinate bit lengths are polynomial in the input and this working precision on the bounded run: using the displayed norm tail, discard draws beyond \(s\sqrt{C(D+\log(\text{call budget}+2))}\) with total failure probability below \(1/100\). Dual coordinate sizes then follow from the written Gram. Cap integer linear algebra sizes by the successful-run coefficient bounds on failed trials.

## Recovering counts and vectors

Write \(c_{P,j}=[z^j]F_P\). Since \(c_{P,0}=0\), at each positive grade \(j\le b\) one obtains the unnormalized moment
\[
 m_{P,j}=c_{P,j}+\sum_{i=1}^{j-1}a_i c_{P,j-i}.
\]
For the quadratic products form the matrix \(M_2=(m_{h_i h_l,j})_{i,l}\). With \(W=(\langle w_i,w_l\rangle)\), the identity \(h(x)^T W^{-1}h(x)=q(x)\) gives \(a_j=\operatorname{tr}(W^{-1}M_2)/j\). This supplies the constant moment at grade \(j\) and starts the next step even if this grade was empty. Neither the Gaussian normalization \(Z(u)\) nor a reference shell count is an input.

For \(a_j>0\), use the monomials in \(h(x)\) of degree at most \(2j\). Their evaluation matrix \(E\), with one row per unknown shell vector, has full row rank by the cardinal polynomials above, since the readings are independent linear coordinates. Its Gram \(E^TE\) is available from the recovered moments through degree \(4j\). Select a maximal independent principal minor by exact rational elimination and call its square nonsingular evaluation matrix \(E_0\). Only the **columns** are selected; \(E_0\) itself is unknown. For each \(i\), moments through degree \(4j+1\) give
\[
 (E_0^TE_0)^{-1} E_0^T \operatorname{diag}(h_i(x)) E_0
   = E_0^{-1}\operatorname{diag}(h_i(x))E_0 .
\]
These commuting matrices have joint eigenspaces of dimension one because the readings distinguish the shell points. Intersect rational eigenspaces successively. It suffices to try integer eigenvalues of magnitude at most \(R\sqrt b\) for each matrix. The resulting tuples invert to the original integer basis. Check norm and lattice membership, and include zero separately. Exact elimination and the determinant bounds for matrices of these sizes stay within the stated bit cost. During eigenspace intersections one may recompute kernels by stacking the original rational eigen-equations, keeping their heights bounded. This is the classical multiplication-matrix method for multivariate moment problems. The integral cardinal polynomials give its degree bound here. [Multivariate Prony reconstruction](https://arxiv.org/abs/1506.00450)

On the joint success event every ball word is returned. Bound the allocated failures of probe selection, moment estimation, arithmetic truncation and sampling by \(1/3\) in total. Explicit sample counts may be increased by an absolute constant. If \(L\) is integral and recovered words of energy at most \(b\) span the ambient real space, one can certify the complete ball independently: those words are also dual vectors, and exact Fincke–Pohst enumeration in the dual of their integer span through \(b\), followed by original membership, costs \(D^{O((b+1)^2)}\operatorname{poly}(\text{bits})\). On inputs promised such a span, retry until it is verified for zero-error expected postprocessing. Absence of a spanning certificate in general leaves the bounded-error guarantee. [Short dual enumeration](REFLECTION_SPAN_PRIOR_ART.md)

## Reducing the cutoff dependence with one sample width

Keep \(H=16(D+1)(b+1)\), \(A=(D+1)^2\), \(R=H^4\), and \(h=4b+1\). Draw all samples at squared width \(S=200\lceil\log_2 H\rceil\). This width already satisfies the probe-conditioning and tail bounds. The cost improvement comes from estimating \(F_P\) at several nearby arguments from this same stream. It uses the degree-doubling interpolation used for scalar theta values. [Earlier scalar interpolation](research-audits/sparse-prime-charts/THETA_DECISION_EVALUATION_AUDIT.md)

Set \(K=2b,\ \Delta=1/(8(b+1)D),\ S_i=S-i\Delta\) for \(0\le i\le K\), and \(r=e^{-\pi S}\). For a draw \(Y\) from the width-\(\sqrt S\) distribution, put
\[
 w_i(Y)=\exp[-\pi q(Y)(1/S_i-1/S)] .
\]
It lies in \([0,1]\). Since \(\mathbb E q(Y)\le DS/(2\pi)\) by the subgaussian bound, \(\mathbb E w_i\ge1-D(S-S_i)/(2S_i)>0.8\). Multiplying the degree-\(k\) Hermite estimator for width \(\sqrt{S_i}\) by \(w_i\) and dividing its expectation by \(\mathbb E w_i\) gives exactly \(F_P(rx_i)\), with \(x_i=e^{\pi i\Delta}\) (here \(i\) is an integer index). Under the actual sampling law the linear readings scaled for \(S_i\) inflate their subgaussian parameters by at most \(\sqrt{S/S_i}<2\). The numerator still has \(L^2\)-norm \(H^{O(b+1)}\). Estimate both expectations by median-of-means and reject a denominator estimate below \(1/2\). To achieve error \(\varepsilon\) in their ratio costs \(H^{O(b+1)}\varepsilon^{-2}\) draws up to logarithmic confidence factors, conditional on the verified probe batch.

Fit a polynomial of degree at most \(K\) to these estimates as values at \(x_i\). The nodes are between one and three and satisfy \(|x_i-x_l|\ge\Delta |i-l|\). The sum over the Lagrange polynomials of their coefficient \(\ell_1\) norms is at most
\[
 4^K\Delta^{-K}\sum_{i=0}^K\frac1{i!(K-i)!}
 \le (200D)^K=:V.
\]
Write \(B_0=5h!R^h\). The Taylor polynomial \(\sum_{j=0}^K c_{P,j}r^jx^j\) has error at these nodes at most \(2 B_0(12Ar)^{K+1}\), by the previous Cauchy bound. Thus its fitted \(j\)-th coefficient, divided by \(r^j\), differs from \(c_{P,j}\), for \(j\le b\), by at most
\[
 V\varepsilon/r^b+2 V B_0 (12A)^{2b+1} r^{b+1}.
\]
Take \(\varepsilon=r^b/(32 V)\). The second term is below \(1/32\): \(200D\le H^2,\ 12A\le H^2,\ B_0\le H^{25(b+1)}\), and \(r\le H^{-900}\). Nearest-integer rounding gives the exact quotient coefficients. The node separations are inverse-polynomial, all interpolation basis coefficient sums are bounded above by \(V\), and all denominators are products of \(O(b)\) differences of size at least \(\Delta\). Computing the Lagrange expressions with a sufficiently large \(O((b+1)\log H)\) guard precision bounds the numerical error by another \(1/32\) after division by \(r^j\). Finite input pairings are evaluated as exact rationals before conversion. Products, measured values and sampled norms stay inside the earlier capped bit budgets with \(\log(\text{call budget})=O((b+1)\log H)\).

Now \(\varepsilon^{-1}=H^{O(b+1)}\), including the rounding in the definition of \(S\). The number of multi-indices, interpolation operations and the exact reconstruction cost are also \(H^{O(b+1)}\operatorname{poly}(\text{written bits})\). All virtual widths share the independent samples used for moment estimation, and every value uses the zero center. The resulting whole-ball guarantee has bounded error. The optional spanning certificate above costs \(D^{O((b+1)^2)}\). Explicit ball output can already be large: \(\mathbb Z^D\) has at least \(2^b\binom Db\) points in the ball for \(b\le D\).

## Access required for the original problem

**Larger sample widths.** With \(H=16(D+1)(b+1)\), the same interpolation works at any supplied rational squared width \(200\lceil\log_2 H\rceil\le S\le H^2\). Work and sample count are bounded by \(\exp(O((b+1)(S+\log H)))\operatorname{poly}(\text{written bits})\). The probe norm cutoff \(2\sqrt{S(D+4)}\) stays within \(H^4\). The virtual temperature gaps stay the same, the reweight denominator lower bound increases, and the estimator variances and interpolation condition number retain their \(H^{O(b+1)}\) bounds. The Taylor remainder only decreases. The new inverse observation precision is \(e^{\pi b S}H^{O(b+1)}\). Arithmetic requires \(O((b+1)(S+\log H))\) guard bits. Thus any fixed polylogarithmic upper bounds on \(b,S\) give quasipolynomial readout in this range. The general marked sampler on the bounded-minimum graphs still has a sufficient squared width at least linear in dimension.

**For a decision query, a scalar mean suffices at the direct proof's width** \(s^2=100(b+1)\lceil\log_2 H\rceil\). At the improved squared width \(S\), a stream of scalar energies suffices to estimate all \(2b+1\) reweighted ratios. Contracting the quadratic Hermite identity in an orthonormal basis gives
\[
 \frac{D s^2/(2\pi)-\mathbb E\,q(Y)}{s^4}
 =\frac{\sum_{x\in L}q(x)u^{q(x)}}{Z(u)}
 =u\,Z'(u)/Z(u).
\]
Thus one estimate of \(\mathbb E\,q(Y)\) to absolute error \(s^4 u^b/32\) recovers every shell count through \(b\) by the same integer extraction. For the scalar series one can bound its numerator on \(|z|=1/(4A)\) by \(\sum_{j\ge1}j/4^j<1\). If its recovered coefficients are \(c_j\), then \(j a_j=\sum_{i=1}^j c_i a_{j-i}\), \(a_0=1\). No probe coordinates enter this decision version. The required accuracy is inverse-polynomial for each fixed cap. A scalar expectation oracle at just this width on the rank-two queries would therefore suffice for the fixed norm-three reduction.

The [exact arithmetic replay](../code/experiments/centered_dual_shell_moments.py) recovers every signed point through squared norm six on \(A_2\), a shear of \(A_2\), and a shear of \(A_2\oplus\mathbb Z\). The last counts by grade were \(1,2,6,12,2,0,18\). It takes normalized coefficients from an independently enumerated coordinate chart as ideal moment data and checks the output against direct enumeration in the written Gram. In all three cases an empty grade has a nonzero normalized quadratic coefficient; deconvolution is necessary. A [second replay](../code/research-audits/cm-packet-audit/centered_shell_moments.py) checks the Poisson sign and normalization through degree ten and recovers the 24 signed \(D_4\) minima. Neither replay draws the number of physical samples required by the general theorem.

The [scalar interval replay](../code/experiments/centered_dual_energy_readout.py) starts on the dual side of \(q(x,y)=x^2+2y^2\). It encloses the centered dual mean by summing through axis coordinate 100 with a proved geometric tail at squared width 12. Direct extraction gives shell counts \(1,2,2,4,2,0,4,0,2\) through grade eight. Reweighting the same base weights to 17 nearby temperatures, interpolating with 1,024-bit interval arithmetic and bounding the Taylor remainder returns all the same normalized coefficients. This is a deterministic summation check on factorized small inputs. [Independent proof and sampling accuracy audit](research-audits/cm-packet-audit/CENTERED_DUAL_SHELL_AUDIT.md)

For a primitive integral rank-one input with any nonempty ball, rotations of one recovered nonzero point span the lattice rationally. In the two norm-six/22 benchmark families the full shortest shell likewise spans. The proof requires no knowledge of coordinate tracks, shell orthogonality, or a chosen torus center. Earlier exact degree-four recovery used supplied moments on an occupied shell coset. The shifted Fourier method obtains short-vector coordinates by sampling the dual at many centers. [Exact shell-coset moments](GAUSSIAN_COSET_MOMENTS.md) · [Shifted Fourier method](HOT_DUAL_FOURIER_SVP.md)

The general marked sampling theorem B(d) requires \(s\ge\mathrm{widthFactor}\cdot\eta_{\rm det}(L^\#)\), with \(\mathrm{widthFactor}\ge\sqrt{D/(2\pi)}\). Here \(\eta_{\rm det}(L^\#)\ge 1/\sqrt{\mu(L)}\) by the shortest primal vector. At every width guaranteed by that bound the single-word first-shell Fourier weight \(e^{-\pi s^2\mu(L)}\) is at most \(e^{-D/2}\). For fixed positive minimum the guaranteed squared width is \(\Omega(D)\), whereas this polynomial-cost extraction uses \(O_b(\log D)\). Classical above-smoothing algorithms also have exponential worst-case time. The reduction prices access and readout at a narrower width. Constructing the centered sampler in quasipolynomial time from an arbitrary marked Gram remains open. A bound on the numerical cap is another hypothesis for using this procedure on arbitrary inputs. [Marked Gaussian theorem](research_sources/formal-math/lattices/PaperDefs/P01/PartTwo.lean) · [Determinant smoothing definition](research_sources/formal-math/lattices/PaperDefs/Common/Lattices.lean) · [Discrete Gaussian sampling above smoothing](https://arxiv.org/abs/1412.7994)
