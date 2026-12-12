# How many Gaussian energy readings distinguish six from twenty-two?

Fix ordinary dimension \(D=2n\) and take one even unimodular lattice from each high-distance graph family. The first has squared minimum six with \(2D\) shortest words. The second has squared minimum 22. The observer knows \(D\) and the common squared width \(S\) and receives independent exact squared lengths \(Q\) of centered discrete Gaussian vectors, with weight \(\exp(-\pi Q/S)\). Let \(T(D,S)\) be the sample count required for success at least \(2/3\) under either hypothesis. As \(D\to\infty\), uniformly along \(\log D=o(S)\) and \(S=o(D)\),
\[
                         \log T(D,S)=(12\pi+o(1))S .
\]
The upper bound uses a single mean threshold shared by all such pairs. The lower bound applies even to an optimal test for a fixed pair of known radial laws and unrestricted processing of the energies. The cost to generate observations and algorithms using the individual vector coordinates or input Gram are separate questions. [Actual graph families and shell cardinality](ODD_GRAPH_WEAK_WORD.md) · [Scalar mean and its Poisson normalization](CENTERED_DUAL_SHELL_RECOVERY.md)

Write \(P_i^u(k)=a_{i,k}e^{-\pi k/u}/Z_i(u)\) for the radial probability at width squared \(u\). All occupied grades \(k\) are even. Constants below are uniform in the graphs. Two estimates give the lower bound.

**Absolute probability differences at an adjustable width.** For \(\log D=o(u)\), \(u=o(D)\), uniformly over every grade \(k\),
\[
 |P_6^u(k)-P_{22}^u(k)|\ \le\ D^{O(1)} e^{-6\pi u}+e^{-cD}.
 \tag{1}
\]
For a comparison with any other even unimodular lattice of dimension \(D\), the same bound holds with two in place of six. Here is a derivation. In the series \(\Theta_i(z)=\sum_k a_{i,k}e^{\pi i k z}\), put \(z=x+i/u\) and \(\Delta=\Theta_6-\Theta_{22}\). The two theta functions have the same modular transformation law. In a standard fundamental domain of height \(Y\), with \(\sqrt3/2\le Y\le u\) for large \(u\), the absolute difference times \(u^{-D/2}\) is \((Y/u)^{D/4}|\Delta(z')|\). The independent cardinal polynomials on each grade give \(a_{i,j}\le\binom{D+2j}{2j}\). Therefore \(\Theta_i(iY)\le(1-e^{-\pi Y/2})^{-D-1}\). Below \(Y=2\) the factor \((2/u)^{D/4}\) dominates this exponential bound. For \(2\le Y\le u/2\) use \(2^{-D/4}(1-e^{-\pi})^{-D-1}=e^{-\Omega(D)}\). For \(u/2\le Y\le u\), the simpler bound \(a_{i,j}\le(D+1)^{2j}\) and equality of the constant and lower coefficients give \(|\Delta(z')|\le 4(D+1)^{12}e^{-6\pi Y}\). The function \(Y^{D/4}e^{-6\pi Y}\) increases up to \(D/(24\pi)\), which eventually exceeds \(u\). The last region contributes at most \(4(D+1)^{12}e^{-6\pi u}\). Poisson gives \(Z_i(u)=u^{D/2}(1+O((D+1)^{12}e^{-6\pi u}))\). Normalizing the characteristic functions and taking their Fourier coefficients proves (1). For general even unimodular lattices both the high-arc estimate and the normalization allow grade two as the first nonconstant term. [Classical theta modularity and independent proof](research-audits/cm-packet-audit/RANDOM_CENTER_COMBINERS.md)

**A lower bound at the center of the tilted distribution.** For \(k=Du/(2\pi)\) an even integer at the same range of widths, each \(P_i^u(k)\) is at least \(D^{-O(1)}\). Compare with \(E_8^{D/8}\) by the grade-two version of (1), whose error is smaller than every inverse power of \(D\). One \(E_8\) radial observation has mean \(4u/\pi+O(u^2 e^{-2\pi u})\), variance \((4/\pi^2+o(1))u^2\), and third absolute centered moment \(O(u^3)\). For the first two statements differentiate the eight-dimensional Poisson identity \(Z(u)=u^4\Theta_{E_8}(iu)\); termwise differentiated fixed-dimensional cold tails are \(O(e^{-2\pi u})\). The moment bound follows from \(Z(2u)/Z(u)\le16\).

By Berry–Esseen the sum of all but one \(E_8\) block lies in \([k-Cu,k-2u]\) with probability \(\Omega(1/\sqrt D)\) for a sufficiently large constant \(C\). Its mean is \(k-4u/\pi+o(u)\); its standard deviation is comparable to \(u\sqrt D\). The interval's Gaussian probability is bounded below by a constant times \((C-2)/\sqrt D\), while the uniform approximation error at its two endpoints is \(O(1/\sqrt D)\) independent of \(C\). Every even residual in \([2u,Cu]\) is a squared length in \(D_8\subset E_8\): put a four-square representation in its first four coordinates, whose sum is even by parity. A single such vector has probability at least \(e^{-\pi C}/Z(u)=\Omega(u^{-4})\) in the remaining block. Multiplication proves the required polynomial lower bound. [Berry–Esseen theorem](https://www.math.uci.edu/~rvershyn/papers/berry-esseen.pdf#page=1)

**Tilting and the lower sample bound.** Both laws give mass at most \(e^{-KS}\) outside
\[
                 |k-DS/(2\pi)|\le C_K S\sqrt{DS}
\]
for any fixed \(K>12\pi\) and an appropriate constant \(C_K\). Indeed for \(|t|\le1/2\), Poisson gives
\[
 \mathbb E_i\exp(t(\pi Q/S-D/2))
 =e^{-tD/2}Z_i(S/(1-t))/Z_i(S)\le 2e^{D t^2}.
\]
Apply the exponential Markov inequality with \(t\) of either sign and magnitude a fixed multiple of \(\sqrt{S/D}\). Within this window put \(u=2\pi k/D=S(1+O_K(\sqrt{S/D}))\). The preceding center bound makes the denominator in the tilted likelihood ratio at least inverse polynomial. Equation (1) then gives
\[
                  P_6^u(k)/P_{22}^u(k)=1+O(e^{-(6\pi-o(1))S}).
\]
Changing from \(u\) back to \(S\) multiplies this ratio by \([Z_6(u)/Z_{22}(u)]/[Z_6(S)/Z_{22}(S)]\). Both normalizer ratios are within \(D^{O(1)}e^{-6\pi \min(S,u)}\) of one. All errors are uniform on the window since \(\log D=o(S)\) and \(S=o(D)\).

For squared Hellinger distance use \(h^2(P,Q)=\tfrac12\sum_k(\sqrt{P(k)}-\sqrt{Q(k)})^2\). On the window the summand is bounded by a constant times \(Q(k)\) times the squared relative error. Its complement costs at most half the sum of its two tail probabilities. Thus \(h^2(P_6^S,P_{22}^S)\le\exp(-(12\pi-o(1))S)\). For \(T\) independent observations the affinity is \((1-h^2)^T\), and total variation is at most \(\sqrt{2T h^2}\). Constant distinguishing advantage therefore requires at least \(\exp((12\pi-o(1))S)\) observations. This square in the exponent uses the centered tilted probability lower bound; a single-observation total-variation estimate alone does not give it.

**A matching test.** Poisson differentiation gives the mean identity
\[
 \frac{DS/(2\pi)-\mathbb E_i Q}{S^2}
    =\frac{\sum_j j\,a_{i,j}e^{-\pi S j}}{\sum_j a_{i,j}e^{-\pi S j}}.
\]
For minimum six the right side is \((12+o(1))D e^{-6\pi S}\). For minimum 22 it is \(o(D e^{-6\pi S})\), by the integral shell bound. Classify by comparing the empirical left side with \(6D e^{-6\pi S}\). Both hot second moments are \(O(D^2 S^2)\), for instance by the same exponential bound with \(t=1/D\). Chebyshev's inequality gives error at most \(1/3\) using \(\operatorname{poly}(D,S)e^{12\pi S}=\exp((12\pi+o(1))S)\) independent readings. The threshold needs \(O(S+\log D)\) bits of numerical precision. Truncation or capping of exceptionally large readings is possible using the displayed tail estimates.

For \(S=(\log D)^2\), the resulting sample count is quasipolynomial. A superpolylogarithmic \(S=o(D)\) already needs superquasipolynomially many scalar observations. The broader regime \(S\ge cD\) has exponentially close one-observation energy laws. Vector-valued probes of a known Gram, coherent access, and methods using measured correlations with its marking retain information beyond the scalar observations in this theorem. [Broad-width bounds](research-audits/cm-packet-audit/RANDOM_CENTER_COMBINERS.md) · [Basis certificate for centered proposals](DUAL_TRIANGULAR_SHELL_COST.md)

## Coherent access to energy readings

The optimal worst-case quantum query count is \(\exp((6\pi+o(1))S)\) in the following preparation-oracle model. Put \(M=\lceil4DS\rceil\) and supply controlled access to a unitary \(U_i\) and its inverse. Measuring the prepared energy register gives \(k'=\min(Q,M)\). The extension of the unitary to other inputs is unrestricted. Each oracle call has unit cost.

For the upper bound rotate an ancilla to acceptance probability \(k'/M\) and use amplitude estimation. Clipping changes each normalized mean by \(e^{-\Omega(D)}\), by integrating the exponential tail above \(M\) using \(Z_i(2S)/Z_i(S)\le 2^{D/2}\). The mean threshold requires additive precision a constant times \(S e^{-6\pi S}\) in the normalized expectation. Amplitude estimation achieves it in \(O(e^{6\pi S}/S)\) queries with bounded error. The arithmetic and rotations require polynomial overhead per query in \(D\) and the description of \(S\), with \(O(S+\log D)\) bits of accuracy. [Brassard, Høyer, Mosca and Tapp, Theorem 12](https://arxiv.org/abs/quant-ph/0005055)

For the lower bound choose allowed preparations with positive real amplitudes \(\lvert\psi_i\rangle=\sum_k\sqrt{\Pr_i(k'=k)}\lvert k\rangle\). Clipping can only increase the affinity by Cauchy–Schwarz in the last bin. Thus \(\|\psi_6-\psi_{22}\|_2\le\sqrt{2}\,h(P_6^S,P_{22}^S)\). With a common blank state orthogonal to the outputs, take \(U_i\) to be the reflection about the hyperplane perpendicular to \((\lvert{\rm blank}\rangle-\lvert\psi_i\rangle)/\sqrt2\). It prepares \(\psi_i\) and satisfies \(\|U_6-U_{22}\|_{\rm op}=O(h)\). Taking inverses or controlled versions preserves this bound. Replacing one oracle call at a time bounds final-state distance by \(O(T h)\) after \(T\) queries. Bounded-error distinguishing therefore needs at least \(\exp((6\pi-o(1))S)\) queries. If only copies of the positive-amplitude states are supplied, squared tensor affinity gives the classical exponent \(12\pi\) even for a joint measurement. Measuring each copy achieves the matching rate. [Single-observation precision](GRAPH_RADIAL_GAUSSIAN_PRECISION.md)

## Allowing a choice of temperatures

Suppose each query may choose its squared width \(v\) in \([S,D^A]\) for fixed \(A\), with the original assumptions on \(S\). The same two optimal exponents hold. Split at \(V=\sqrt{SD}\). Between \(S\) and \(V\), the Hellinger bound is uniform, since \((\log D)/S\to0\) and \(V/D\to0\). For \(v\ge V\), the general modular estimate gives \(d_{\rm TV}\le\exp(-c\min(D,v))\) for such polynomially bounded widths. Here \(\min(D,v)/S\to\infty\) uniformly, and \(h^2\le d_{\rm TV}\). Thus each available squared Hellinger distance is at most \(\epsilon=\exp(-(12\pi-o(1))S)\). For classical adaptive decisions, integrate one conditional affinity at a time along the common histories. The transcript affinity is at least \((1-\epsilon)^T\). For quantum queries at any specified finite set of widths, use the reflection constructions controlled by the width register. Their block-diagonal operator difference is the largest single-block difference. This covers a superposition of admissible width choices. Both upper bounds use just \(v=S\). [Uniform broad-width estimate](research-audits/cm-packet-audit/RANDOM_CENTER_COMBINERS.md#a-metric-reading-from-the-child)

For a finite arithmetic check, the [Hellinger replay](../code/experiments/radial_hellinger.py) uses exact modular-form coefficients and rigorous Gaussian tail bounds on direct sums of \(E_8^3\) and the Leech lattice, whose first unequal squared grade is two. It checks twelve dimension/width combinations and the two-copy affinity identity. These inputs test the observation and state-overlap calculations; the norm-six/22 theorem above is analytic.

## Worst-case bounds for the full norm-six decision class

The same rates hold for the **full energy-only norm-six problem** on free even unimodular marked rank-two inputs with no words of squared norm two or four. They also hold for recovering all scalar shell counts through six in the class containing these inputs. The graph pair gives the lower bounds. For the upper bounds it suffices to know integrality, unimodularity and \(D\). In particular, the test does not require knowing that a positive input has \(2D\) words at grade six.

To see this, put \(r=e^{-\pi S}\) and \(Z(z)=\sum_j a_j z^j\). The cold mean is \(F(r)\) for \(F(z)=zZ'(z)/Z(z)\), with integral coefficients \(c_j\). On \(|z|\le 1/(4(D+1)^2)\), the shell bound implies \(|Z(z)-1|\le1/3\) and \(|zZ'(z)|\le4/9\). Hence \(|c_j|\le(4(D+1)^2)^j\). For any fixed cutoff \(b\) with \(\log D=o(S)\), the error at each step of recovering \(c_1,\dots,c_b\) by successive nearest-integer rounding from a single reading of \(F(r)\) with error \(r^b/8\) is below \(1/2\). Indeed after subtracting earlier exact terms and dividing by \(r^j\), the remaining tail is \(O((4(D+1)^2)^{j+1}r)=o(1)\). Finally \(j a_j=\sum_{\ell=1}^j c_\ell a_{j-\ell}\). Arithmetic at \(O_b(S+\log D)\) bits of accuracy suffices.

By the hot mean identity this needs error \(S^2 r^b/8\) in the observed mean. A sample average with polynomial second moment gives query upper bound \(\operatorname{poly}(D,S)e^{2\pi b S}\). Coherent estimation of the mean divided by \(M=\lceil4DS\rceil\) gives \(\operatorname{poly}(D,S)e^{\pi b S}\), since the clipping bias is \(e^{-\Omega(D)}=o(r^b/M)\). At \(b=6\), the lower bounds from the opposite graph families therefore match both upper exponents even when input cardinalities are unknown. This counts actual observations or energy-oracle calls. An efficient Gram-based supplier at polylogarithmic squared width would compose with the existing norm-three search-to-decision reduction. [Rank-one norm-three search reduction](BOUNDED_MINIMUM_FREE_EVEN_DECISION.md)
