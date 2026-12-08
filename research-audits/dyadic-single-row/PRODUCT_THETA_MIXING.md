# The index required by an exact change of Gaussian product coordinates

One way to use joint information about a shortest word is to duplicate a theta series and change variables so that the new energy again splits into independent unary energies. Over a degree-\(n\) CM field, any such linear change that mixes \(s\) coordinates has index product at least \(s^n\). This remains true with arbitrarily many replicas, different positive weights at every archimedean place, and different fractional ideals on the two sides.

Let \(L=\bigoplus_{j=1}^d I_j,\ M=\bigoplus_{i=1}^d J_i\) in \(K^d\), in their respective product coordinates. All ideals are nonzero fractional ideals of the maximal order \(R\). Let \(A\in\mathrm{GL}_d(K)\). At every complex place suppose \(A^*W_{\rm out}A=W_{\rm in}\) for two positive diagonal matrices, which may vary by place. This is the exact condition that the transformed quadratic exponent separates with the two specified sets of weights. Put
\[
 N=AL\cap M,\qquad i_-=[AL:N],\qquad i_+=[M:N].
\]
If a column of \(A\) has \(s\) nonzero entries, then \(i_-i_+\ge s^n\). The same assertion holds for each row.

For a column \(j\), set \(p_l=A_{lj}(A^{-1})_{jl}\). At each place the identity for \(A^*\) gives \(p_l=|A_{lj}|^2(W_{\rm out})_{ll}/(W_{\rm in})_{jj}\). The nonzero \(p_l\) are totally positive and sum to one. Set \(\mathfrak b_-=\mathrm{Ann}_R(AL/N)\), \(\mathfrak b_+=\mathrm{Ann}_R(M/N)\). Then \({\rm N}\mathfrak b_\pm\le i_\pm\). Locally the exponent of the annihilator is the largest elementary-divisor exponent, bounded by their sum. We have \(\mathfrak b_- A_{lj}I_j\subseteq J_l\) and \(\mathfrak b_+(A^{-1})_{jl}J_l\subseteq I_j\). Thus \(p_l\mathfrak b_-\mathfrak b_+\subseteq R\). Every nonzero \(p_l\) has \(|{\rm N}_{K/\mathbb Q}p_l|\ge1/(i_-i_+)\). Taking the geometric mean across embeddings and using its superadditivity on nonnegative vectors gives
\[
       1\ge\sum_l |{\rm N}_{K/\mathbb Q}p_l|^{1/n}
                  \ge s(i_-i_+)^{-1/n}.
\]
The analogous expansion of a diagonal entry of \(AA^{-1}\) gives the row assertion. The bound is sharp for \(A=\left(\begin{smallmatrix}1&1\\1&-1\end{smallmatrix}\right)\) on two copies of \(R\), with \((i_-,i_+)=(1,2^n)\) and a factor two between the diagonal forms. Translations and linear source characters do not change the index computation.

Consequently even a chain of adaptively chosen exact product-to-product changes with quasipolynomial index on **both** sides at each step acts monomially on unary inputs for sufficiently large \(n\). It can rescale and permute factors. A branching recursion that explicitly enumerates all cosets on both sides of its first mixing change has an exponential-size table on at least one side. This conclusion does not preclude contracting the table symbolically, using a collective quantum measurement, or retaining correlated nonproduct states. [Earlier integral two-copy obstruction](../../INTEGRAL_MIXING.md) · [Earlier ramified centered Gaussian bound](../../RAMIFIED_GAUSSIAN_COMBINATION_LIMIT.md)

## A scalar contraction one can actually evaluate

For the actual scalar graph \(\Lambda=\Gamma_H(Q)\) in ordinary dimension \(D=2n\), \(Q\Lambda^\#\) is isometric to \(\Lambda\) and \(\det\Lambda=Q^{D/2}\), with determinant here denoting covolume. For \(Z(s)=\sum_{x\in\Lambda}\exp(-\pi s\|x\|^2)\), Poisson gives \(Z(s)=(Qs)^{-D/2}Z(1/(Q^2s))\). Two independent centered samples at \(s\) have equal parity in \(\Lambda/2\Lambda\) with probability \(Z(2s)^2/Z(s)^2\), by the integral half-sum and half-difference substitution. At the explicitly known temperature \(s=1/(\sqrt2 Q)\) the answer for every input is exactly
\[
                        2^{-D/2}.
\]
This computes a global scalar in polynomial bit time, including when the minima of the inputs differ. Keeping a fixed difference \(c\) in place of zero gives probability \(\sum_b p_b p_{b+c}\le\sum_b p_b^2\) by Cauchy–Schwarz, where \(p_b\) are the parity probabilities. Hence a preselected menu of \(B\) differences retains probability at most \(B2^{-D/2}\). The same inequality applies if the menu is computed from the input before the two samples are drawn. Conditioning by direct rejection costs at least \(2^{D/2}/B\) pairs at this temperature. Standard amplitude amplification of that event uses a number of preparation and inverse calls of order the inverse square root of its probability. This is distinct from the algebraic index bound, which by itself makes no probability claim. [General parity identities and earlier combiner analysis](PARITY_THETA_DUPLICATION_AUDIT.md) · [Graph duality](HALVING_AND_BINARY_TRELLIS.md)
